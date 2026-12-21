"""Extract only the selected member of a remote ZIP and verify its CRC."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import re
import struct
import time
from urllib.request import Request, urlopen
import zipfile
import zlib

URL = "https://zenodo.org/records/21713660/files/COMET_ome_tiff.zip?download=1"
MEMBER = "COMET_ome_tiff/core03_comet.ome.tif"


def fetch(byte_range):
    request = Request(URL, headers={"Range": f"bytes={byte_range}", "User-Agent": "core03-replay/1.0"})
    for attempt in range(5):
        try:
            with urlopen(request, timeout=45) as response:
                match = re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)", response.headers.get("Content-Range", ""))
                if response.status != 206 or match is None:
                    raise RuntimeError("Server did not return the requested range")
                start, end, total = map(int, match.groups())
                expected = f"{start}-{end}" if not byte_range.startswith("-") else f"-{end - start + 1}"
                if expected != byte_range:
                    raise RuntimeError(f"Unexpected Content-Range {match.group()}")
                payload = response.read()
                if len(payload) != end - start + 1:
                    raise RuntimeError("Truncated range")
                return payload, start, total
        except (OSError, RuntimeError) as error:
            if attempt == 4:
                raise
            print(f"Retry {attempt + 1} for {byte_range}: {error}", flush=True)
            time.sleep(2 ** (attempt + 1))


class DirectoryTail(io.BytesIO):
    """Expose absolute ZIP offsets with only the trailing directory in memory."""
    def __init__(self, data, offset):
        super().__init__(data)
        self.offset = offset

    def seek(self, offset, whence=0):
        if whence == 0:
            if offset < self.offset:
                raise OSError("Seek before downloaded directory")
            offset -= self.offset
        return super().seek(offset, whence) + self.offset

    def tell(self):
        return super().tell() + self.offset


def extract(target):
    if target.is_file():
        h = hashlib.sha256()
        with target.open("rb") as stream:
            for block in iter(lambda: stream.read(2**20), b""):
                h.update(block)
        if h.hexdigest() != json.loads(Path(__file__).with_name("download.json").read_text())["sha256"]:
            raise ValueError(f"Existing Core03 file differs: {target}")
        print("Verified original Core03 member", target)
        return
    target.parent.mkdir(parents=True, exist_ok=True)
    tail, offset, archive_size = fetch("-4096")
    with zipfile.ZipFile(DirectoryTail(tail, offset)) as archive:
        entry = archive.getinfo(MEMBER)
    start = entry.header_offset
    header, _, _ = fetch(f"{start}-{start + 29}")
    data = struct.unpack("<I5H3I2H", header)
    if data[0] != 0x04034B50 or entry.flag_bits & 1 or entry.compress_type not in (0, 8):
        raise RuntimeError("Unsupported ZIP member")
    name_size, extra_size = data[-2:]
    name, _, _ = fetch(f"{start + 30}-{start + 29 + name_size}")
    if name.decode("utf-8") != MEMBER:
        raise RuntimeError("Unexpected local ZIP member name")
    start += 30 + name_size + extra_size
    end = start + entry.compress_size
    decoder = zlib.decompressobj(-15) if entry.compress_type == 8 else None
    sha256 = hashlib.sha256()
    crc32 = 0
    temporary = target.with_suffix(".partial")
    with temporary.open("wb") as output:
        for begin in range(start, end, 16 * 2**20):
            stop = min(end, begin + 16 * 2**20)
            payload, _, total = fetch(f"{begin}-{stop - 1}")
            if total != archive_size:
                raise RuntimeError("Archive size changed during download")
            raw = decoder.decompress(payload) if decoder else payload
            output.write(raw)
            sha256.update(raw)
            crc32 = zlib.crc32(raw, crc32)
            print(f"{stop - start}/{entry.compress_size} member bytes fetched", flush=True)
        if decoder and not decoder.eof:
            raise RuntimeError("Incomplete deflate stream")
        if output.tell() != entry.file_size or crc32 != entry.CRC:
            raise RuntimeError("ZIP member CRC or size disagrees with directory")
    if sha256.hexdigest()!="2f3820a9d97a46c93615968ad2285a84e831090396c4e9d8a62e6db5e7a0b4ee":
        raise ValueError("Source SHA-256 mismatch")
    temporary.replace(target)
    summary = dict(url=URL, doi="10.5281/zenodo.21713660", version="v1", license="CC BY 4.0",
                   archive_bytes=archive_size, archive_md5_reported="fa68e63f269005e8d8d7e6c6d8fde44a",
                   member=MEMBER, member_bytes=entry.file_size, zip_crc32=f"{crc32:08x}",
                   sha256=sha256.hexdigest(), transported_zip_member_bytes=entry.compress_size)
    target.with_name(target.name+".download.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("output", type=Path)
    extract(cli.parse_args().output)
