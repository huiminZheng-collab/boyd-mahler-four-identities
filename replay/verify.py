"""Verify the signed file list and all listed bytes. Requires cryptography."""
from hashlib import sha256
from pathlib import Path
from cryptography.hazmat.primitives.serialization import load_pem_public_key
from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PublicKey

root = Path(__file__).resolve().parents[1]
raw = (root / 'MANIFEST.sha256').read_bytes()
key_bytes = (root / 'verify-key.pem').read_bytes()
key = load_pem_public_key(key_bytes)
if not isinstance(key, Ed25519PublicKey):
    raise ValueError("Expected Ed25519")
key.verify((root / 'MANIFEST.sha256.sig').read_bytes(), raw)
names = set()
for line in raw.decode("ascii").splitlines():
    digest, name = line.split("  ", 1)
    p = (root / name).resolve()
    if not p.is_relative_to(root) or name in names or p.relative_to(root).as_posix() != name:
        raise ValueError(name)
    if sha256(p.read_bytes()).hexdigest() != digest:
        raise ValueError(name)
    names.add(name)
if not {"paper.tex", "target.tex", "two.tex", "three.tex", "comparison.tex", "real.tex", "paper.pdf", "verify-key.pem", "replay/verify.py"} <= names:
    raise ValueError("Incomplete file list")
print("Ed25519 signature and", len(names), "file hashes verified")
print("SHA256 of MANIFEST.sha256", sha256(raw).hexdigest())
print("SHA256 of verify-key.pem", sha256(key_bytes).hexdigest())
