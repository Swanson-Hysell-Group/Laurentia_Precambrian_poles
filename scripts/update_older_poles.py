"""Update the older (pre-1780 Ma) Laurentia poles from the global compilation table.

``data/older_Laurentia_poles.csv`` carries the Laurentia poles older than the
site-level compilation in the 71-column Nordic layout. It was extracted from the
June 2026 workshop workbook (``extract_older_poles.py``) and since edited by
hand (Indin, 8/27/2026; Minto, 11/24/2026). This script brings it up to date with
Table S1 of the global compilation (Evans et al., in prep.; the 2 December 2026
table), which carries 39 of the 71 columns: the values of those columns are
taken from Table S1 for every older Laurentia pole it lists, except where this
project has made a different choice (``KEEP``). MagIC contribution IDs come from
the MagIC back-fill of Table S1 (existing contributions only).

Columns of the Nordic layout that Table S1 does not carry (dp/dm, the fixed-f
blocks, Q criteria, REF/method, Comment, ...) are left as they are, and
``age diff`` is recomputed when the age bracket changes. Poles are matched by
ROCKNAME (``ALIASES`` for the three named differently); this project's ROCKNAMEs
are kept because the notebooks and the pole map link by them.

    python scripts/update_older_poles.py path/to/TableS1.xlsx [path/to/table_s1_magic_ids.csv]
"""

import csv
import os
import re
import sys

import openpyxl

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OLDER_CSV = os.path.join(ROOT, 'data', 'older_Laurentia_poles.csv')
AGE_CUTOFF = 1780   # Ma; Table S1 Laurentia poles older than this

# Table S1 ROCKNAME -> this project's ROCKNAME, where they differ.
ALIASES = {
    'MEAN Pearson A, Peninsular sill, Kilohigok basin (Mara River) sill':
        'MEAN Pearson A/Peninsular sill/Kilohigok basin sill',
    'MEAN Seton, Akaitcho River, Mara Formations': 'MEAN Seton/Akaitcho/Mara',
}

# Table S1 column -> older_Laurentia_poles.csv column.
COLUMNS = {
    'Terrane': 'Terrane', 'GPMDB RESULT#': 'GPMDB RESULT#',
    'COMPONENT': 'COMPONENT', 'TESTS': 'TESTS', 'TILT': 'TILT',
    'SLAT': 'SLAT', 'SLONG': 'SLONG', 'B': 'B', 'N': 'N', 'DEC': 'DEC',
    'INC': 'INC', 'PLAT': 'PLAT', 'PLONG': 'PLONG', 'A95': 'A95',
    'R1': 'R1', 'R2': 'R2', 'R3': 'R3', 'R4': 'R4', 'R5': 'R5', 'R6': 'R6',
    'R7': 'R7', 'Rsum': 'Rsum', 'Grade (this study)': 'Grade',
    'Grade E+21': 'Grade E+21', 'nominal age': 'nominal age',
    'lomagage': 'lomagage', 'himagage': 'himagage',
    'POLE AUTHORS': 'POLE AUTHORS', 'YEAR': 'YEAR', 'JOURNAL': 'JOURNAL',
    'VOLUME': 'VOLUME', 'PAGES / DOC#': 'VPAGES', 'TITLE': 'TITLE',
    'Lithology': 'Lithology',
}

# Values this project keeps, ROCKNAME -> columns (or 'all').
KEEP = {
    # The nine-dyke pole of Hamilton et al. (2016), adopted 11/24/2026; Table
    # S1 carries the Evans and Halls (2010) recalculation.
    'Minto dykes': 'all',
    # Indin dykes: B = 20 was kept here until 12/18/2026. Nick (12/18/2026):
    # Dave Evans's B = 16 in Table S1 is his deliberate call (he is a co-author
    # of Liu et al., 2024), so it is adopted. The pole and direction are
    # unchanged: the 20-dyke mean of Liu et al. (2024, Table 3).
}

MAGIC_ID_KINDS = {'modern', 'legacy GPMDB load', 'private',
                  'modern, pole row missing'}


def cell_text(value):
    """A Table S1 cell as text, without a spurious '.0' on whole numbers."""
    if value is None:
        return ''
    if isinstance(value, float) and value.is_integer():
        return str(int(value))
    return str(value).strip()


def same(a, b, column):
    try:
        fa, fb = float(a), float(b)
    except ValueError:
        return a.strip() == b.strip()
    if column in ('SLONG', 'PLONG', 'DEC'):
        return abs((fa - fb + 180) % 360 - 180) < 0.051
    return abs(fa - fb) < 0.051


def read_table_s1(path):
    ws = openpyxl.load_workbook(path, data_only=True).worksheets[0]
    header = [c.value for c in ws[1]]
    rows = []
    for r in range(2, ws.max_row + 1):
        values = [ws.cell(row=r, column=i + 1).value for i in range(len(header))]
        rec = {}
        for h, v in zip(header, values):
            rec.setdefault(h, v)          # first ROCKNAME column
        rec['sheet row'] = r
        rows.append(rec)
    return rows


def read_magic_ids(path):
    ids = {}
    if path and os.path.exists(path):
        with open(path, newline='', encoding='utf-8') as fh:
            for rec in csv.DictReader(fh):
                if rec['id_kind'] in MAGIC_ID_KINDS and rec['magic_id']:
                    ids[int(rec['sheet_row'])] = rec['magic_id']
    return ids


def main(table_path, magic_ids_path=None):
    with open(OLDER_CSV, newline='', encoding='utf-8-sig') as fh:
        reader = csv.reader(fh)
        header = next(reader)
        rows = list(reader)
    col = {}
    for i, h in enumerate(header):
        col.setdefault(h, i)
    rockname2 = [i for i, h in enumerate(header) if h == 'ROCKNAME'][1]
    by_name = {r[col['ROCKNAME']].strip(): r for r in rows}
    magic_ids = read_magic_ids(magic_ids_path)

    changes = []
    for rec in read_table_s1(table_path):
        terrane = str(rec.get('Terrane') or '')
        age = rec.get('nominal age')
        if not terrane.startswith('Laurentia') or age is None or \
                float(age) <= AGE_CUTOFF:
            continue
        name = ALIASES.get(str(rec['ROCKNAME']).strip(),
                           str(rec['ROCKNAME']).strip())
        if name not in by_name:
            print(f'not in older_Laurentia_poles.csv: {name}')
            continue
        row = by_name[name]
        keep = KEEP.get(name, [])
        if keep == 'all':
            continue
        for s1_col, col_name in COLUMNS.items():
            if col_name in keep:
                continue
            new = cell_text(rec[s1_col])
            if col_name == 'SLONG' and new:
                new = f'{float(new) % 360:g}'
            old = row[col[col_name]]
            if not same(old, new, col_name):
                changes.append((name, col_name, old, new))
                row[col[col_name]] = new
        magic_id = magic_ids.get(rec['sheet row'])
        if magic_id and row[col['MAGIC #']].strip() != magic_id:
            changes.append((name, 'MAGIC #', row[col['MAGIC #']], magic_id))
            row[col['MAGIC #']] = magic_id
        # Keep the second ROCKNAME column and the age span consistent.
        row[rockname2] = row[col['ROCKNAME']]
        try:
            span = float(row[col['himagage']]) - float(row[col['lomagage']])
            if not same(row[col['age diff']], f'{span:g}', 'age diff'):
                row[col['age diff']] = f'{span:g}'
        except ValueError:
            pass

    with open(OLDER_CSV, 'w', newline='', encoding='utf-8-sig') as fh:
        writer = csv.writer(fh)
        writer.writerow(header)
        writer.writerows(rows)
    for name, column, old, new in changes:
        print(f'{name}: {column}: {old!r} -> {new!r}')
    print(f'{len(changes)} values changed in {OLDER_CSV}')


if __name__ == '__main__':
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(*sys.argv[1:3])
