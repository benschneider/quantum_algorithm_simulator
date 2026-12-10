"""Materialize six untruncated highCD FCIDUMPs from Zenodo record 4769113."""

import argparse
import hashlib
import os
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.request import Request, urlopen
import zipfile
import zlib

URL = "https://zenodo.org/api/records/4769113/files/integrals.zip/content"
ARCHIVE_BYTES = 10_775_167_366
# ZIP member's raw DEFLATE payload start, compressed length, SHA-256 of original text.
MEMBERS = {
    "II-highCD-cas6-fb-8e6o.txt": (
        6344106690,
        3174,
        "b44b08d93b72295cf3595f1d6120b0f9519ab5d66aa77477784519b2978b704f",
    ),
    "II-III-highCD-cas6-fb-8e6o.txt": (
        6371462729,
        3242,
        "a9eb09e2a66115d97b23942ead9079574e59712dfa1d14a7f9f264cbbe2bce79",
    ),
    "II-highCD-cas6-fb-34e26o.txt": (
        6321538090,
        733686,
        "3d3ababd15fef11bc63d4fca1aae0d7fb09bcb147a620697c04267a22562812a",
    ),
    "II-III-highCD-cas6-fb-38e29o.txt": (
        6344109949,
        1117711,
        "d89e6b039880bd9e68661f6ae878f8026a40067ce6ed73800a939c4580a94710",
    ),
    "II-highCD-cas6-fb-70e64o.txt": (
        6322271857,
        21834754,
        "24df30790f32559dfdd908ba7ae1569545fa64bd2725b39fff646b690f2a9fe3",
    ),
    "II-III-highCD-cas6-fb-74e65o.txt": (
        6345227745,
        26234901,
        "cd4cf67ac2679cd0799a3950cfe2c70c6bd67de7a516ad0eb20a5297e31e99a9",
    ),
}


def materialize(dest, name, archive=None):
    start, length, expected = MEMBERS[name]
    target = dest / name
    if target.exists():
        with target.open("rb") as handle:
            if hashlib.file_digest(handle, "sha256").hexdigest() != expected:
                raise ValueError(
                    f"Existing file differs from the published input: {target}"
                )
        return
    bundled = Path(__file__).with_name("inputs") / name
    if archive is not None:
        with zipfile.ZipFile(archive) as z:
            data = z.read("leitnerCatalyst/highCD/" + name)
    elif bundled.is_file():
        data = bundled.read_bytes()
    else:
        end = start + length - 1
        request = Request(
            f"{URL}?member={name}", headers={"Range": f"bytes={start}-{end}"}
        )
        with urlopen(request, timeout=120) as response:
            if (
                response.status != 206
                or response.headers.get("Content-Range")
                != f"bytes {start}-{end}/{ARCHIVE_BYTES}"
            ):
                raise ValueError(
                    "Unexpected ZIP byte range. Supply the published ZIP with --archive."
                )
            data = zlib.decompress(response.read(length + 1), -15)
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"Published member digest mismatch: {name}")
    with NamedTemporaryFile(dir=dest, delete=False) as tmp:
        try:
            tmp.write(data)
            tmp.close()
            os.replace(tmp.name, target)
        finally:
            Path(tmp.name).unlink(missing_ok=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "destination", type=Path, nargs="?", default=Path("target/catalyst-energy")
    )
    parser.add_argument("--archive", type=Path, help="local copy of integrals.zip")
    args = parser.parse_args()
    args.destination.mkdir(parents=True, exist_ok=True)
    for member in MEMBERS:
        materialize(args.destination, member, args.archive)
        print(member, flush=True)
