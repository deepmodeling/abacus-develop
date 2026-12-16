"""Check the expected rank-local exit; a timeout or distributed cleanup is a failure."""
import subprocess
import sys

result = subprocess.run(sys.argv[1:], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
print(result.stdout, end="")
if result.returncode == 77:
    sys.exit(77)
expected = "rank-local allocation failure injected" in result.stdout
unexpected = "unexpected distributed cleanup" in result.stdout
sys.exit(0 if result.returncode == 1 and expected and not unexpected else 1)
