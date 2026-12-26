#!/usr/bin/env python3
"""Inspect text members of B. Paxton, MESA r7385, DOI 10.5281/zenodo.2630724.
Original reader by dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
https://creativecommons.org/licenses/by/4.0/
Fixed uncompressed or DEFLATE payloads only. Verify local header, CRC, size and SHA-256. No extraction,
imports, compilation or execution of the archive. Standard library, Python 3.9+.
"""
import argparse
from hashlib import sha256
from pathlib import Path
from urllib.request import Request, urlopen
import re
import struct
import zlib

URL = "https://zenodo.org/records/2630724/files/mesa-r7385.zip"
GRID = "zams_z2m2_y28.data"
# Relative member name, absolute compressed payload offset, compressed and
# uncompressed byte counts, SHA-256 of the decoded bytes for this release.
ITEMS = (
    ("const/public/const_def.f90", 173159750, 3580, 12090,
     "21ff65ed968a10373f205929ed51ead5a9b325b7151ea872417f97793e803cc9"),
    ("data/version_number", 1002586863, 5, 5,
     "a110eccd163766a1ed074111f030f94042572774205f61f3035c7644ff863d8b"),
    ("data/star_data/zams_models/zams_z2m2_y28.data", 1009305084, 2488730, 12338554,
     "650794df6cfffbd062febab080963e3aedd40eec1337e6ca6cb56c23f6804fea"),
    ("star/defaults/controls.defaults", 6988544, 53126, 235013,
     "086bb99cf821f2d79500972df3fbb57ed1c4b4c3ed33339ac6fc66a75fdad54f"),
    ("star/defaults/star_job.defaults", 6974647, 13797, 59783,
     "8c59416945367ac26c3aa51fa23ae665da485c25e869817b99c3d17058174e01"),
    ("star/job/run_star_support.f90", 6084691, 17132, 121901,
     "e708c3352475edc0787a7e778ab41c8776eb32caa56131c419b9381a92810d13"),
    ("star/private/adjust_mass.f90", 6647275, 10924, 62198,
     "30d24ee05fe6361bce80920c40e696719094241e5aed5882f428b0980dfa05b7"),
    ("star/private/do_one_utils.f90", 6840163, 10859, 64871,
     "8f578f30b999bdc0bacdec9bbba0cd72d8c0d52833af120f83b6050941d280df"),
    ("star/private/evolve.f90", 6556691, 15333, 89782,
     "116717cdb8af890cc533d5c8d80cd56e4c1b6b8aedc5e4f26f85c31669edf68a"),
    ("star/private/evolve_support.f90", 6597530, 5622, 34657,
     "8ddb6aaa14db9cbedfa11fb5ac8266cd36769d3888cb794b33b8e97d99c98690"),
    ("star/private/history.f90", 6471005, 17112, 124204,
     "46fbe8de674301467303e491526b6b7f0f3363c6f5b0cd2b65f82e7a1c220de3"),
    ("star/private/hydro_vars.f90", 6733249, 19019, 117647,
     "f4a11adaf6ca5b8b449cad3aed3ee2881dbef97915cde45a903dc26bd2daa57e"),
    ("star/private/init.f90", 6440364, 11673, 66802,
     "9d8390740fc4c781707a90bd045d3ef0f050a05f3fe44965973f4c9cf8c59769"),
    ("star/private/init_model.f90", 6836655, 3410, 16000,
     "11d87d4c7f00fba98b3490811ccee3851257dad5327a7040819909a6c01016af"),
    ("star/private/read_model.f90", 6792111, 6130, 32372,
     "66eb44364a702e95ad8273adf017305cda3b7b7be090c5396928303236f4c554"),
    ("star/private/report.f90", 6752360, 13865, 80056,
     "3ddbe634a3a956fd7a30e6331e10a9e206aa11afabda87bf48e1ef236ffded08"),
    ("star/private/star_utils.f90", 6937609, 16017, 87212,
     "f89f8da1718a4cf632a6532f235281db928c05f14c34b494ad24de423452b211"),
    ("star/private/timestep.f90", 6612782, 17139, 128067,
     "b0d5e40be592dc2b3e5dab2266cf3c148be957d93e14f418e1943dd9f0d703ea"),
    ("star/private/winds.f90", 6630012, 7845, 35992,
     "f1daf058ec060f7053fef602d592a3217fcb984a3a24679580463472aa4fe8a8"),
    ("star/public/star_lib.f90", 6015374, 15794, 111999,
     "f14fb448c79b94d65964f7dc320888a2c5dd2d4a390701ae60a2be0d24042e75"),
)

CATALOG = {Path(row[0]).name: row for row in ITEMS}


ARCHIVE_BYTES = 1051632129
# In this release all selected ZIP local headers have a 28-byte extra field.
# These spans group the 20 named files into six HTTP requests for a full check.
RANGES = ((6015281, 6031611), (6084593, 6101823), (6440274, 7041670),
          (173159655, 173163330), (1002586775, 1002586868),
          (1009304970, 1011793814))


def read_part(start, end, archive):
    if archive is None:
        interval = f"{start}-{end-1}"
        request = Request(URL, headers={"Range": "bytes="+interval,
                                        "Accept-Encoding": "identity"})
        with urlopen(request, timeout=90) as stream:
            if (stream.status != 206 or stream.headers.get("Content-Range") !=
                    f"bytes {interval}/{ARCHIVE_BYTES}"):
                raise ValueError("Unexpected archive response. Use a local ZIP.")
            block = stream.read(end-start+1)
    else:
        if archive.stat().st_size != ARCHIVE_BYTES:
            raise ValueError("wrong archive size")
        with archive.open("rb") as f:
            f.seek(start)
            block = f.read(end-start)
    if len(block) != end-start:
        raise ValueError("unexpected range length")
    return block


def header(name):
    path, offset = CATALOG[name][:2]
    return offset-30-len("mesa-r7385/"+path)-28


def checked(name, content):
    path, _, _, size, digest = CATALOG[name]
    if len(content) != size or sha256(content).hexdigest() != digest:
        raise ValueError("different member: "+path)
    return content


def verify_member(name, block, start):
    path, offset, packed, size, digest = CATALOG[name]
    pos = header(name)-start
    sig, _, flags, method, _, _, crc, n, m, nlen, extra = struct.unpack_from(
        "<4s5H3I2H",block,pos)
    if (sig != b"PK\x03\x04" or flags or method not in (0,8)
            or (n,m) != (packed,size) or nlen+extra+30+pos != offset-start
            or block[pos+30:pos+30+nlen] != ("mesa-r7385/"+path).encode("ascii")):
        raise ValueError("unexpected ZIP header: "+path)
    content = block[offset-start:offset-start+packed]
    if method == 8:
        decoder = zlib.decompressobj(-15)
        content = decoder.decompress(content,size+1)
        if not decoder.eof or decoder.unused_data:
            raise ValueError("bad DEFLATE stream: "+path)
    if zlib.crc32(content) != crc:
        raise ValueError("CRC mismatch: "+path)
    return checked(name,content)


def load(name, archive=None, local=None):
    _, offset, packed, size, _ = CATALOG[name]
    if local is not None:
        with local.open("rb") as f:
            return checked(name,f.read(size+1))
    start = header(name)
    return verify_member(name, read_part(start,offset+packed,archive), start)


def verify_release(archive=None):
    remaining = dict(CATALOG)
    for start,end in RANGES:
        block = read_part(start,end,archive)
        for name in list(remaining):
            path, offset, packed, _, digest = remaining[name]
            if header(name) >= start and offset+packed <= end:
                verify_member(name,block,start)
                print(digest,path)
                del remaining[name]
    if remaining:
        raise ValueError("incomplete archive range list")


def scan_controls(archive=None):
    """Check exact identifier references, including a pair of positive controls."""
    # This contiguous slice contains star/{public,job,private} and a makefile.
    raw = read_part(6015200,6953626,archive)
    expected = "7a8bf9dc1602b4bbe8d583df9b8adecb8486b2fdc21d5dbf17bfeb026f4be33d"
    if sha256(raw).hexdigest() != expected:
        raise ValueError("different star sources")
    print("compressed byte span [6015200,6953626) SHA256",expected)
    keys = ("retry_hold","min_abs_mdot_for_change_limits","min_abs_mdot_factor",
            "max_abs_mdot_factor","backup_hold","mass_change_full_on_dt")
    pattern = re.compile(rb"\b(?:"+"|".join(keys).encode("ascii")+rb")\b",re.I)
    found = {key:{} for key in keys}
    pos = count = 0
    while pos<len(raw):
        sig, _, flags, method, _, _, crc, n, m, nlen, extra = struct.unpack_from(
            "<4s5H3I2H",raw,pos)
        if sig != b"PK\x03\x04" or flags or method not in (0,8):
            raise ValueError("unexpected local header")
        name = raw[pos+30:pos+30+nlen].decode("ascii")
        pos += 30+nlen+extra
        content = raw[pos:pos+n]
        pos += n
        if method == 8:
            content = zlib.decompress(content,-15)
        if len(content)!=m or zlib.crc32(content)!=crc:
            raise ValueError("bad member: "+name)
        if name.endswith("/") or name=="mesa-r7385/star/make/makefile":
            continue
        if not name.startswith(tuple("mesa-r7385/star/"+d+"/" for d in ("private","public","job"))):
            raise ValueError(name)
        count += 1
        for k,line in enumerate(content.splitlines(),1):
            # This is a textual search. Do not discard comments or quoted strings.
            for key in set(pattern.findall(line.lower())):
                found[key.decode("ascii")].setdefault(name.split("star/",1)[1],[]).append(k)
    if count!=142 or pos!=len(raw):
        raise ValueError("incomplete control scan")
    print("members under star/{public,job,private}",count)
    for key,places in found.items():
        print(key,places)
        if key in keys[:4] and set(places)!={"private/star_controls.inc","private/ctrls_io.f90"}:
            raise ValueError("control search: "+key)
    if not ("private/evolve.f90" in found["backup_hold"] and
            "private/winds.f90" in found["mass_change_full_on_dt"]):
        raise ValueError("positive controls")


def options(parser):
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--zip", type=Path, help="local unmodified mesa-r7385.zip")
    source.add_argument("--zams", type=Path, help="local uncompressed "+GRID+" (default: HTTPS)")


def grid_rows(archive=None, local=None):
    raw = load(GRID, archive, local)
    lines = raw.splitlines()
    result = []
    start = 41
    for line in lines[9:39]:
        m, nz = line.split()
        if (lines[start].split()[0] != b"M/Msun" or
                int(lines[start+1].split()[1]) != int(nz) or
                lines[start+3].split()[:5] != [b"lnd", b"lnT", b"lnR", b"L", b"dq"]):
            raise ValueError("wrong ZAMS block")
        a, b = [lines[start+i].split() for i in (4, 5)]
        if a[0] != b"1" or b[0] != b"2":
            raise ValueError("zone indices")
        # Use the eight-place mass from the file index as in init_model.f90.
        result.append((m.decode(), start+5, a[3:6], b[3:5]))
        start += 5+int(nz)
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--zip", type=Path)
    action = cli.add_mutually_exclusive_group()
    action.add_argument("--show", nargs=3, metavar=("BASENAME", "FIRST", "LAST"))
    action.add_argument("--scan-controls",action="store_true",
                        help="scan names in 142 SHA-verified star files, no code execution")
    args = cli.parse_args()
    if args.scan_controls:
        scan_controls(args.zip)
    elif args.show:
        member, a, b = args.show
        if member not in CATALOG:
            cli.error("unknown member")
        lines = load(member, args.zip).decode("utf-8", "replace").splitlines()
        if not 1 <= int(a) <= int(b) <= len(lines):
            cli.error("bad range")
        print(CATALOG[member][0], CATALOG[member][-1])
        for i in range(int(a), int(b)+1):
            print(i, lines[i-1])
    else:
        verify_release(args.zip)
