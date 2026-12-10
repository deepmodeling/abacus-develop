"""Attach the traceless ionic SOC from a matched FR ONCV atom to a scalar V4 NC dataset.

Only diagonal Kleinman-Bylander D matrices are supported. The scalar local potential,
charge, core fields, and radial XC reconstruction stay together. No PAW data are used.
"""
import argparse
from copy import deepcopy
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from prepare_sphere_projectors import prepare as prepare_xc
import xml.etree.ElementTree as ET

import numpy as np


def fingerprint(data):
    value = 14695981039346656037
    for byte in data:
        value = (value ^ byte) * 1099511628211 & ((1 << 64) - 1)
    return f"{value:016x}"


def numbers(node):
    return np.fromstring(node.text, sep=" ")


def table(values):
    data = np.asarray(values).ravel()
    return "\n" + "\n".join(" ".join(f"{v:.15e}" for v in data[i:i+4])
                             for i in range(0, len(data), 4)) + "\n"


def oncv_input(root):
    lines = root.findtext("PP_INFO/PP_INPUTFILE").splitlines()
    return [line.split() for line in lines if line.strip() and not line.lstrip().startswith("#")]


def j_channels(l):
    return (0.5,) if l == 0 else (l-0.5, l+0.5)


def prepare(scalar, donor_path, destination, strength):
    if not (0.0 <= strength <= 1.0):
        raise ValueError("SOC scale must be between zero and one")
    scalar_bytes = scalar.read_bytes()
    root = ET.fromstring(scalar_bytes)
    match = re.search(rb"<UPF version=.*?</UPF>", donor_path.read_bytes(), re.S)
    if not match:
        raise ValueError("No UPF in the fully relativistic atomic output")
    donor = ET.fromstring(match[0])
    h, hfr = root.find("PP_HEADER"), donor.find("PP_HEADER")
    tags = ("element","pseudo_type","functional","z_valence","l_max","core_correction")
    if (h.get("has_so") != "F" or hfr.get("has_so") != "T"
            or h.get("pseudo_type") != "NC" or h.get("core_correction") != "T"
            or any(h.get(tag).strip() != hfr.get(tag).strip() for tag in tags)
            or oncv_input(root) != oncv_input(donor)):
        raise ValueError("Expected scalar and relativistic PBE NC atoms with the same ONCV input")
    element = h.get("element").strip()
    sidecar = Path(str(scalar)+".tb09").read_text()
    first, body = sidecar.split("\n",1)
    magic, digest, symbol, count, ns, nr = first.split()
    if (magic, digest, symbol) != ("ABACUS_TB09_NC_V1",fingerprint(scalar_bytes),element):
        raise ValueError("Scalar sidecar does not belong to this UPF")

    mesh = numbers(root.find("PP_MESH/PP_R"))
    frmesh = numbers(donor.find("PP_MESH/PP_R"))
    shared = min(len(mesh),len(frmesh))
    np.testing.assert_allclose(mesh[:shared],frmesh[:shared],atol=1e-12,rtol=0)
    nl = ET.Element("PP_NONLOCAL")
    so = ET.Element("PP_SPIN_ORB")
    # Split the spin-independent starting orbitals; their spin trace is unchanged.
    starting = root.find("PP_PSWFC")
    waves = list(starting)
    starting.clear()
    for wave in waves:
        l = int(wave.get("l"))
        occ = float(wave.get("occupation"))
        for j in j_channels(l):
            idx = len(starting)+1
            chi = deepcopy(wave)
            chi.tag = f"PP_CHI.{idx}"
            new_occ = occ*(2*j+1)/(2*(2*l+1))
            chi.set("index",str(idx))
            chi.set("occupation",f"{new_occ:.14g}")
            starting.append(chi)
            label = chi.get("label","")
            n = re.match(r"\s*(\d+)",label)
            ET.SubElement(so,f"PP_RELWFC.{idx}",index=str(idx),lchi=str(l),jchi=str(j),
                          nn=n.group(1) if n else str(l+1),els=label,oc=str(new_occ)).text="\n"
    h.set("number_of_wfc",str(len(starting)))
    maps, ds = [], []
    # Keep the source radial labels for exact per-projector trace and splitting checks.
    for family, source in (("sr",root),("fr",donor)):
        block = source.find("PP_NONLOCAL")
        betas = [node for node in block if node.tag.startswith("PP_BETA.")]
        dij = numbers(block.find("PP_DIJ")).reshape(len(betas),len(betas))
        np.testing.assert_allclose(dij,np.diag(np.diag(dij)),rtol=0,atol=1e-13)
        for i, beta in enumerate(betas):
            l = int(beta.get("angular_momentum"))
            if family=="fr" and l==0:
                continue
            source_j = None if family=="sr" else float(donor.find(f"PP_SPIN_ORB/PP_RELBETA.{i+1}").get("jjj"))
            if source_j is not None and source_j not in j_channels(l):
                raise ValueError("Invalid spin-orbit projector")
            values = numbers(beta)
            if len(values) < int(beta.get("cutoff_radius_index")) or np.any(values[len(mesh):]):
                raise ValueError("Source projector extends beyond the target mesh")
            model = np.zeros_like(mesh)
            n = min(len(values),len(model))
            model[:n] = values[:n]
            if family=="sr":
                maps.append(len(ds))
            by_j = {}
            for j in j_channels(l):
                scale = 1.0 if family=="sr" else strength*((j==source_j)-(2*source_j+1)/(2*(2*l+1)))
                d = float(dij[i,i]) * scale
                ds.append(d)
                by_j[j] = d
                idx=len(ds)
                new=ET.SubElement(nl,f"PP_BETA.{idx}",beta.attrib.copy())
                new.set("index",str(idx)); new.set("size",str(len(mesh)))
                new.text=table(model)
                ET.SubElement(so,f"PP_RELBETA.{idx}",index=str(idx),lll=str(l),jjj=str(j)).text="\n"
            average=sum((2*j+1)*v for j,v in by_j.items())/(2*(2*l+1))
            expected=dij[i,i] if family=="sr" else 0.0
            np.testing.assert_allclose(average,expected,atol=2e-12,rtol=2e-12)
            if l:
                diff=by_j[l+0.5]-by_j[l-0.5]
                expected=0 if family=="sr" else strength*dij[i,i]*(1 if source_j>l else -1)
                np.testing.assert_allclose(diff,expected,atol=2e-12,rtol=2e-12)

    if len(maps)!=int(count):
        raise ValueError("Auxiliary radial count disagrees with the scalar parent")
    # ABACUS enumerates radial zetas consecutively within each l in its two-center table.
    betas=list(nl)
    relations=[so.find(f"PP_RELBETA.{i+1}") for i in range(len(ds))]
    order=sorted(range(len(ds)),key=lambda i:int(betas[i].get("angular_momentum")))
    inverse={old:new for new,old in enumerate(order)}
    for beta,rel in zip(betas,relations):
        nl.remove(beta)
        so.remove(rel)
    ds=[ds[i] for i in order]
    maps=[inverse[i] for i in maps]
    for new,old in enumerate(order,1):
        beta,rel=betas[old],relations[old]
        beta.tag=f"PP_BETA.{new}"; beta.set("index",str(new))
        rel.tag=f"PP_RELBETA.{new}"; rel.set("index",str(new))
        nl.append(beta); so.append(rel)
    dij_node = ET.SubElement(nl,"PP_DIJ",type="real",size=str(len(ds)**2),columns="4")
    dij_node.text=table(np.diag(ds))
    old=root.find("PP_NONLOCAL")
    index=list(root).index(old)
    root.remove(old)
    root.insert(index,nl)
    root.append(so)
    h.set("number_of_proj",str(len(ds))); h.set("has_so","T"); h.set("relativistic","full")
    h.set("generated","V4_pro scalar NC plus matched ONCV ionic SOC")
    h.set("comment",f"Scalar V4 reconstruction and traceless FR ionic operator; SOC scale {strength}")
    ET.indent(root)
    # ABACUS UPF 2.0 reader tokenizes the header as <tag followed by attributes.
    data=ET.tostring(root,encoding="utf-8")+b"\n"
    if np.count_nonzero(np.asarray(ds))==0:
        raise ValueError("Empty nonlocal ionic operator")
    destination.mkdir(parents=True,exist_ok=True)
    target=destination/(element+".upf")
    target.write_bytes(data)
    Path(str(target)+".tb09").write_text(
        f"ABACUS_TB09_NC_SPIN_V2 {fingerprint(data)} {element} {count} {ns} {nr}\n"
        +str(len(ds))+" "+" ".join(map(str,maps))+"\n"+body)
    print(f"{element}: {count} scalar radial XC projectors, {len(ds)} ionic radial terms; SOC scale {strength}")

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scalar_upf",type=Path)
    parser.add_argument("relativistic_output",type=Path)
    parser.add_argument("destination",type=Path)
    parser.add_argument("--soc-scale",type=float,default=1.0)
    args=parser.parse_args()
    with TemporaryDirectory() as staging:
        prepare(args.scalar_upf,args.relativistic_output,Path(staging),args.soc_scale)
        symbol = ET.parse(args.scalar_upf).find('PP_HEADER').get('element').strip()
        prepare_xc(Path(staging)/(symbol+'.upf'),args.destination)
