"""Verify the distributed text files against the release manifest, allowing CRLF."""
import hashlib
from pathlib import Path


def main():
    root = Path(__file__).resolve().parent
    manifest = root / "SHA256SUMS.txt"
    entries = manifest.read_text(encoding="utf-8").splitlines()
    if not entries:
        raise ValueError("Empty manifest")
    for entry in entries:
        digest, name = entry.split("  ", 1)
        path = (root / name).resolve()
        if not path.is_relative_to(root):
            raise ValueError("Path outside release directory")
        data = path.read_bytes().replace(b"\r\n", b"\n")
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"File differs from the release: {name}")
    print(f"Verified {len(entries)} files for version {(root / 'VERSION').read_text().strip()}.")


if __name__ == "__main__":
    main()

