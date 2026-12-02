#!/usr/bin/env python3
"""Exercise the installer download helper against local HTTP/HTTPS faults."""

import contextlib
import hashlib
import http.server
import os
from pathlib import Path
import socket
import ssl
import subprocess
import tempfile
import threading
import time
import unittest
from urllib.parse import parse_qs, urlsplit


TOOL_KIT = Path(__file__).resolve().parents[1] / "scripts" / "tool_kit.sh"
PAYLOAD = b"toolchain download regression\n"
DIGEST = hashlib.sha256(PAYLOAD).hexdigest()


@contextlib.contextmanager
def serve(statuses, tls=None, delay_first=0, cached_redirect=False, query_redirect=False):
    class Handler(http.server.BaseHTTPRequestHandler):
        def do_GET(self):
            index = self.server.requests
            self.server.requests += 1
            self.server.paths.append(self.path)
            if (cached_redirect or query_redirect) and urlsplit(self.path).path.endswith("/archive"):
                fresh = self.headers.get("Cache-Control") == "no-cache"
                if query_redirect:
                    # Model an intermediary that ignores revalidation headers.
                    fresh = "abacus_download" in parse_qs(urlsplit(self.path).query)
                self.send_response(302)
                self.send_header("Location", "/fresh" if fresh else "/expired")
                self.send_header("Content-Length", "0")
                self.end_headers()
                return
            if index == 0:
                time.sleep(delay_first)
            status = statuses[min(index, len(statuses) - 1)]
            if (cached_redirect or query_redirect) and self.path == "/expired":
                status = 618
            body = PAYLOAD if status == 200 else b"injected HTTP failure\n"
            try:
                self.send_response(status)
                self.send_header("Content-Length", str(len(body)))
                self.end_headers()
                self.wfile.write(body)
            except (BrokenPipeError, ConnectionResetError):
                pass  # Expected when testing an idle-read timeout.

        def log_message(self, *_args):
            pass

    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    server.requests = 0
    server.paths = []
    if tls:
        server.socket = tls.wrap_socket(server.socket, server_side=True)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    scheme = "https" if tls else "http"
    url = f"{scheme}://127.0.0.1:{server.server_port}/archive?version=1&format=xz"
    try:
        yield server, url
    finally:
        server.shutdown()
        thread.join()
        server.server_close()


class DownloadTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.certs = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.certs.cleanup)
        cls.cert = Path(cls.certs.name) / "cert.pem"
        key = Path(cls.certs.name) / "key.pem"
        subprocess.run(
            ["openssl", "req", "-x509", "-newkey", "rsa:2048", "-nodes",
             "-days", "1", "-subj", "/CN=localhost", "-addext",
             "subjectAltName=DNS:localhost,IP:127.0.0.1",
             "-keyout", str(key), "-out", str(cls.cert)],
            check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        )
        cls.tls = ssl.SSLContext(ssl.PROTOCOL_TLS_SERVER)
        cls.tls.load_cert_chain(cls.cert, key)

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.directory = Path(self.temp.name)
        self.archive = self.directory / "package with spaces.tar.xz"
        self.wgetrc = self.directory / "wgetrc"
        self.wgetrc.write_text("use_proxy = off\ncache = on\n")

    def download(self, url, policy="smart", digest=DIGEST, pack=False, github_origin=None):
        env = os.environ.copy()
        env.update(LC_ALL="C", WGETRC=str(self.wgetrc),
                   DOWNLOAD_CERT_POLICY=policy,
                   PACK_RUN="__TRUE__" if pack else "__FALSE__",
                   SCRIPT_NAME="download-test", BUILDDIR=str(self.directory))
        # Route only the GitHub entry-point hostname to our local cache model.
        # The production URL construction and all Wget HTTP handling still run.
        setup = ""
        if github_origin:
            env["TEST_GITHUB_ORIGIN"] = github_origin
            setup = '''wget() {
              local args=()
              local arg
              for arg in "$@"; do
                case "$arg" in
                  https://github.com/*)
                    arg="${TEST_GITHUB_ORIGIN}${arg#https://github.com}" ;;
                esac
                args+=("$arg")
              done
              command wget "${args[@]}"
            }; '''
        return subprocess.run(
            ["bash", "-eu", "-c",
             setup + 'source "$1"; download_pkg_from_url "$2" "$3" "$4"; '
             'echo INSTALL_REACHED',
             "download-test", str(TOOL_KIT), digest, str(self.archive), url],
            env=env, text=True, stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT, timeout=110,
        )

    def assert_success(self, result):
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertEqual(self.archive.read_bytes(), PAYLOAD)
        self.assertIn("INSTALL_REACHED", result.stdout)

    def assert_failure(self, result, status):
        self.assertEqual(result.returncode, status, result.stdout)
        self.assertFalse(self.archive.exists(), result.stdout)
        self.assertNotIn("INSTALL_REACHED", result.stdout)

    def test_plain_http_success(self):
        with serve([200]) as (server, url):
            self.assert_success(self.download(url))
            self.assertEqual(server.requests, 1)

    def test_cached_redirect_is_revalidated(self):
        with serve([200], cached_redirect=True) as (server, url):
            # The control gets the stale redirect and an expired-token error.
            control = subprocess.run(
                ["wget", "--no-verbose", "--server-response", "--no-proxy",
                 "-O", os.devnull, url],
                text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                env=dict(os.environ, LC_ALL="C", WGETRC=str(self.wgetrc)),
                timeout=10,
            )
            self.assertEqual(control.returncode, 8, control.stdout)
            self.assertIn("618", control.stdout)
            self.assertEqual(server.requests, 2)
            result = self.download(url)
            self.assert_success(result)
            self.assertEqual(server.requests, 4)
            self.assertIn("302", result.stdout)
            self.assertNotIn("618", result.stdout)

    def test_github_release_refreshes_cache_key_and_preserves_query(self):
        with serve([200], query_redirect=True) as (server, url):
            # Revalidation headers alone cannot fix this cache model.
            result = self.download(url)
            self.assert_failure(result, 8)
            self.assertIn("618", result.stdout)
            origin = f"http://127.0.0.1:{server.server_port}"
            for query in ("", "?version=1&format=xz#fragment"):
                with self.subTest(query=query):
                    github_url = "https://github.com/owner/project/releases/download/v1/archive" + query
                    self.assert_success(self.download(github_url, github_origin=origin))
                    parameters = parse_qs(urlsplit(server.paths[-2]).query)
                    self.assertTrue(parameters["abacus_download"][0])
                    if query:
                        self.assertEqual(parameters["version"], ["1"])
                        self.assertEqual(parameters["format"], ["xz"])
            self.assertEqual(server.requests, 6)
            first = parse_qs(urlsplit(server.paths[2]).query)["abacus_download"]
            second = parse_qs(urlsplit(server.paths[4]).query)["abacus_download"]
            self.assertNotEqual(first, second)

    def test_transient_http_errors_recover(self):
        for status in (429, 500, 502, 503, 504):
            with self.subTest(status=status), serve([status, status, 200]) as (server, url):
                result = self.download(url)
                self.assert_success(result)
                self.assertEqual(server.requests, 3)
                self.assertIn(str(status), result.stdout)
                self.assertNotIn("certificate verification failed", result.stdout)

    def test_persistent_http_error_fails_after_three_attempts(self):
        with serve([503]) as (server, url):
            result = self.download(url)
            # Wget treats exhausted retryable HTTP responses as network errors.
            self.assert_failure(result, 4)
            self.assertEqual(server.requests, 3)
            self.assertIn("503", result.stdout)
            self.assertIn("wget exit 4", result.stdout)
            self.assertNotIn("certificate verification failed", result.stdout)

    def test_not_found_is_not_retried_even_in_pack_mode(self):
        for policy in ("strict", "smart", "skip"):
            for pack in (False, True):
                with self.subTest(policy=policy, pack=pack), serve([404]) as (server, url):
                    result = self.download(url, policy=policy, pack=pack)
                    self.assert_failure(result, 8)
                    self.assertEqual(server.requests, 1)
                    self.assertIn("404", result.stdout)
                    self.assertNotIn("certificate verification failed", result.stdout)

    def test_checksum_mismatch_is_fatal(self):
        with serve([200]) as (server, url):
            result = self.download(url, digest="0" * 64)
            self.assert_failure(result, 1)
            self.assertEqual(server.requests, 1)
            self.assertIn("Checksum", result.stdout)

    def test_connection_refusal_retains_network_diagnostic(self):
        # Reserve an unused port without listening, avoiding another service.
        with socket.socket() as reserved:
            reserved.bind(("127.0.0.1", 0))
            port = reserved.getsockname()[1]
            result = self.download(f"http://127.0.0.1:{port}/archive")
        self.assert_failure(result, 4)
        self.assertIn("Connection refused", result.stdout)
        self.assertIn("wget exit 4", result.stdout)
        self.assertNotIn("certificate verification failed", result.stdout)

    def test_idle_read_timeout_recovers(self):
        with serve([200], delay_first=31) as (server, url):
            result = self.download(url)
            self.assert_success(result)
            self.assertEqual(server.requests, 2)
            self.assertIn("timed out", result.stdout.lower())

    def test_strict_tls_rejects_untrusted_certificate(self):
        with serve([200], tls=self.tls) as (server, url):
            result = self.download(url, policy="strict")
            self.assert_failure(result, 5)
            self.assertEqual(server.requests, 0)
            self.assertIn("wget exit 5", result.stdout)
            self.assertNotIn("retrying without certificate verification", result.stdout)

    def test_trusted_tls_succeeds_without_fallback(self):
        self.wgetrc.write_text(f"use_proxy = off\nca_certificate = {self.cert}\n")
        with serve([200], tls=self.tls) as (server, url):
            result = self.download(url, policy="strict")
            self.assert_success(result)
            self.assertEqual(server.requests, 1)
            self.assertNotIn("retrying without certificate verification", result.stdout)

    def test_smart_tls_fallback_retains_retries_and_checksum(self):
        with serve([503, 200], tls=self.tls) as (server, url):
            result = self.download(url)
            self.assert_success(result)
            self.assertEqual(server.requests, 2)
            self.assertIn("wget exit 5: certificate verification failed", result.stdout)

    def test_explicit_skip_tls_succeeds_without_smart_fallback(self):
        with serve([200], tls=self.tls) as (server, url):
            result = self.download(url, policy="skip")
            self.assert_success(result)
            self.assertEqual(server.requests, 1)
            self.assertNotIn("retrying without certificate verification", result.stdout)


if __name__ == "__main__":
    unittest.main(verbosity=2)
