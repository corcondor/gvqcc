# Make a patched-build kernel folder.  usage: mkmod.py <scratch> <label> <patchfile.py> [salts]
# <patchfile.py> defines PATCHES = [(space, rel, old, new, count), ...] and optionally NEW_FILES = {(space, rel): text}.
import json, pathlib, sys
S = pathlib.Path(sys.argv[1]); label = sys.argv[2]; pf = pathlib.Path(sys.argv[3])
salts = sys.argv[4].split(',') if len(sys.argv) > 4 else ['', 'notebook-verification']
user = (S / "sr" / "user.txt").read_text(encoding="utf-8").strip()
ns = {}
exec(compile(pf.read_text(encoding="utf-8"), str(pf), "exec"), ns)
head = "LABEL = %r\nSALTS = %r\nPATCHES = %r\nNEW_FILES = %r\n" % (label, salts, ns["PATCHES"], ns.get("NEW_FILES", {}))
code = (S / "sr" / "kern" / "kg_common.py").read_text(encoding="utf-8") + "\n" + head + "\n" + \
       (S / "p889" / "snip_verify.py").read_text(encoding="utf-8") + "\n" + (S / "p889" / "main_qv2mod.py").read_text(encoding="utf-8")
compile(code, label, "exec")
name = "qv2-" + label
slug = "gvqcc-claude-" + name
folder = S / "p889" / "kg" / name
folder.mkdir(parents=True, exist_ok=True)
(folder / (name + ".py")).write_text(code, encoding="utf-8")
meta = {"id": user + "/" + slug, "title": slug, "code_file": name + ".py", "language": "python", "kernel_type": "script",
        "is_private": True, "enable_gpu": False, "enable_tpu": False, "enable_internet": False, "keywords": [],
        "dataset_sources": ["mliston/vqcc-milestone-generators-32-30740"], "kernel_sources": [],
        "competition_sources": ["google-verifiable-quantum-circuit-compilation"], "model_sources": []}
(folder / "kernel-metadata.json").write_text(json.dumps(meta, indent=1), encoding="utf-8")
print("kernel folder", folder.name, len(code), "bytes, patches", len(ns["PATCHES"]))
