"""Pack the scientific source files listed by the Makefile with fixed metadata."""

import sys
from hashlib import sha256
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo


ROOT = Path(__file__).resolve().parent


def main(names):
    if not names:
        raise SystemExit("Use make bundle to supply the scientific source list.")
    files = {name: (ROOT / name).read_bytes() for name in names}
    manifest = "".join(f"{sha256(data).hexdigest()}  {name}\n"
                       for name, data in sorted(files.items())).encode("ascii")
    (ROOT / "SHA256SUMS").write_bytes(manifest)
    files["SHA256SUMS"] = manifest
    output = ROOT / "cubic-nest-source.zip"
    with ZipFile(output, "w") as archive:
        for name, data in sorted(files.items()):
            info = ZipInfo(f"cubic-nest/{name}", (2026, 12, 1, 0, 0, 0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            archive.writestr(info, data, compress_type=ZIP_DEFLATED, compresslevel=9)
    print(f"{sha256(output.read_bytes()).hexdigest()}  {output.name}")


if __name__ == "__main__":
    main(sys.argv[1:])
