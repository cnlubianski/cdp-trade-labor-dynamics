#!/usr/bin/env python3
"""Fill replication/inputs/ (and reference/authors_figures/) from the authors' replication package.

The authors' files are not in this repo.  Download the Econometrica supplement for Caliendo, Dvorkin and
Parro (2019), unzip it somewhere, and point this script at the folder:

    python3 tools/populate_inputs.py /path/to/13758_Data_and_Programs [more folders ...]

The paper itself (CDP.pdf) and the supplement PDF (ECTA13758SUPP.pdf) are read by the figure-digitising
stage; if you keep them in a separate folder, pass that folder as a second argument.

inputs/MANIFEST.csv lists every file the replication expects, with its size and sha256.  The script walks
the folder you give it, matches files by name, and copies a file only if its sha256 agrees with the
manifest (so the right "mu.mat" or "Base_year.mat" is picked when several packages ship one).

Files over 100 MB are not copied by default: run_all.sh finds them at run time if you export
CDP_SUPPLEMENT=/path/to/13758_Data_and_Programs.  Use --copy-large to copy them anyway.
Rows whose status is "derived" are made by tools/extract_Ldyn.py and tools/extract_diagmu.py instead.
"""
import argparse, csv, hashlib, os, shutil, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BIG = 100 * 1024 * 1024

def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 22), b''):
            h.update(chunk)
    return h.hexdigest()

def name_is_zip4(path):
    return os.path.basename(path) == 'CDP_codes_four_sectors.zip'

def four_sector_zip(index, dest, dry):
    """The authors ship the four-sector code as a folder; the replication reads it as a zip.  Zip the folder if it is there."""
    for hit in index.get('Base_year_four_sectors.mat', []):
        folder = os.path.dirname(hit)
        if not dry:
            os.makedirs(os.path.dirname(dest), exist_ok=True)
            shutil.make_archive(dest[:-4], 'zip', os.path.dirname(folder), os.path.basename(folder))
        print(f'  note: zipped {folder} -> {dest} (sha256 not checked, this is a re-zip of the authors\' folder)')
        return True
    return False

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('supplement', nargs='+', help="folder(s) holding the authors' replication package and papers (searched recursively)")
    ap.add_argument('--copy-large', action='store_true', help='also copy files over 100 MB')
    ap.add_argument('--dry-run', action='store_true', help='report what would be copied, copy nothing')
    a = ap.parse_args()

    index = {}
    for top in a.supplement:
        for d, _, files in os.walk(top):
            for f in files:
                index.setdefault(f, []).append(os.path.join(d, f))

    rows = list(csv.DictReader(open(os.path.join(ROOT, 'inputs', 'MANIFEST.csv'))))
    n_ok = n_have = 0; missing = []; large = []; derived = []
    for r in rows:
        dest = os.path.join(ROOT, r['path'])
        # a file may have been renamed on the way in (e.g. Figure_1.pdf from three folders -> Figure_101/102/...),
        # so also try the basename of original_name, without any leading 8-hex-digit attachment prefix
        orig = os.path.basename(r['original_name']); orig = orig[9:] if len(orig) > 9 and orig[8] == '-' and all(c in '0123456789abcdef' for c in orig[:8]) else orig
        names = [os.path.basename(r['path']), orig]
        status = r['status']
        if status.startswith('derived'):
            derived.append(r['path']); continue
        if not r['bytes'].isdigit():          # the 693 MB Baseline_economy.mat row: not needed, see STATUS.md
            continue
        size = int(r['bytes'])
        if os.path.exists(dest) and os.path.getsize(dest) == size:
            n_have += 1; continue
        if size > BIG and not a.copy_large:
            large.append(r['path']); continue
        hit = next((c for nm in names for c in index.get(nm, []) if os.path.getsize(c) == size and sha256(c) == r['sha256']), None)
        if hit is None and name_is_zip4(r['path']):
            made = four_sector_zip(index, dest, a.dry_run)
            if made: n_ok += 1; continue
        if hit is None:
            missing.append(r['path']); continue
        if not a.dry_run:
            os.makedirs(os.path.dirname(dest), exist_ok=True); shutil.copy2(hit, dest)
        n_ok += 1
    print(f'copied {n_ok}, already in place {n_have}, not found {len(missing)}, left external (>100 MB) {len(large)}, derived {len(derived)}')
    for p in missing: print('  NOT FOUND (name or sha256 does not match):', p)
    for p in large: print('  external, found at run time via CDP_SUPPLEMENT:', p)
    for p in derived: print('  derived, build with tools/extract_*.py:', p)
    if missing: sys.exit(1)

if __name__ == '__main__':
    main()
