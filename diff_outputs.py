"""Bitwise diff of two output dirs of run_local.py (or slice JSON): every numeric and string field except
timings and memory. Usage: python -I diff_outputs.py <dir A> <dir B>"""
import glob, json, os, struct, sys

SKIP = {'seconds', 'wall', 'maxrss_mb'}


def walk(a, b, path, out):
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k in SKIP:
                continue
            if k not in a or k not in b:
                out.append((path + '.' + k, a.get(k, '<missing>'), b.get(k, '<missing>')))
            else:
                walk(a[k], b[k], path + '.' + str(k), out)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            out.append((path, f'len {len(a)}', f'len {len(b)}'))
        for i, (x, y) in enumerate(zip(a, b)):
            walk(x, y, f'{path}[{i}]', out)
    elif isinstance(a, float) and isinstance(b, float):
        if struct.pack('<d', a) != struct.pack('<d', b) and not (a != a and b != b):
            out.append((path, a, b))
    elif a != b:
        out.append((path, a, b))


def main(da, db):
    n_files = n_fields = 0
    diffs = []
    for fa in sorted(glob.glob(os.path.join(da, '*.json'))):
        fb = os.path.join(db, os.path.basename(fa))
        if not os.path.exists(fb):
            continue
        n_files += 1
        out = []
        walk(json.load(open(fa)), json.load(open(fb)), os.path.basename(fa)[:-5], out)
        diffs += out
    print(f'{n_files} galaxies compared; {len(diffs)} differing fields')
    for d in diffs[:40]:
        print('  ', d)


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
