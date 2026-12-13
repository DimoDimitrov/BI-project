"""
    python main.py search [--organism X] [--taxon X] [--group X] [--min-len N] [--max-len N]
    python main.py show <accession>
    python main.py group <taxon group>
    python main.py stats [--by group|class|order]
    python main.py align <A> <B> [--local] [--gap N] [--matrix]
    python main.py query <sequence or accession> [--top N]
"""
import argparse
import sys
from pathlib import Path

import psycopg

import align
import analysis
from db import query

OUTPUT_DIR = Path(__file__).parent / "output"
REFERENCE = "P68871"  # human hemoglobin beta (HBB): the reference for identity and differences

STAT_COLUMNS = {"group": "taxon_group", "class": "class", "order": '"order"'} # mapping for the columns in the database


# ---------- printing helpers ----------

def print_table(columns, rows):
    """Print rows as a table; every column is as wide as its longest value."""
    # 1. Width of each column
    widths = []
    for k in range(len(columns)):
        width = len(str(columns[k]))
        for row in rows:
            if len(str(row[k])) > width:
                width = len(str(row[k]))
        widths.append(width)

    # 2. Header, a line of dashes, then the rows
    print_row(columns, widths)
    dashes = []
    for width in widths:
        dashes.append("-" * width)
    print("  ".join(dashes))
    for row in rows:
        print_row(row, widths)


def print_row(values, widths):
    cells = []
    for k in range(len(values)):
        cells.append(str(values[k]).ljust(widths[k]))
    print("  ".join(cells))


# ---------- search and show ----------

def cmd_search(args):
    # Every filter the user gives adds one condition
    conditions = []
    params = []
    if args.organism:
        conditions.append("(organism_latin ILIKE %s OR organism_common ILIKE %s)")
        params.append(f"%{args.organism}%")
        params.append(f"%{args.organism}%")
    if args.taxon:
        conditions.append('(phylum ILIKE %s OR class ILIKE %s OR "order" ILIKE %s OR family ILIKE %s OR genus ILIKE %s)')
        for _ in range(5):  # one value for each %s
            params.append(f"%{args.taxon}%")
    if args.group:
        conditions.append("taxon_group ILIKE %s")
        params.append(f"%{args.group}%")
    if args.min_len is not None:
        conditions.append("length >= %s")
        params.append(args.min_len)
    if args.max_len is not None:
        conditions.append("length <= %s")
        params.append(args.max_len)

    sql = "SELECT accession, organism_latin, organism_common, taxon_group, length FROM proteins"
    if conditions:
        sql += " WHERE " + " AND ".join(conditions)
    sql += " ORDER BY taxon_group, organism_latin"

    columns, rows = query(sql, params)
    if rows:
        print_table(columns, rows)
    print(f"\n{len(rows)} record(s) found.")


def cmd_show(args):
    columns, rows = query("SELECT * FROM proteins WHERE accession ILIKE %s", (args.accession,))
    if not rows:
        print(f"No record with accession '{args.accession}'.")
        return 1
    record = rows[0]
    sequence = ""
    for k in range(len(columns)):
        if columns[k] == "sequence":
            sequence = record[k]
        else:
            print(f"{columns[k]:<24}{record[k]}")
    print(f"\nsequence ({len(sequence)} aa):")
    print(sequence)


# ---------- group analysis ----------

def cmd_group(args):
    # 1. The records of the group (the database only filters, every number is computed in analysis.py)
    _, rows = query(
        'SELECT accession, organism_latin, "order", length, sequence, taxon_group FROM proteins '
        "WHERE taxon_group ILIKE %s",
        (f"%{args.name}%",),
    )
    if not rows:
        _, groups = query("SELECT DISTINCT taxon_group FROM proteins ORDER BY taxon_group")
        print(f"No taxon group matches '{args.name}'. Available groups:")
        for group in groups:
            print(f"  {group[0]}")
        return 1

    lengths = []
    group_names = []
    for row in rows:
        lengths.append(row[3])
        if row[5] not in group_names:
            group_names.append(row[5])
    print(f"Group:   {', '.join(group_names)}")
    print(f"Records: {len(rows)}")

    # 2. Summary of the sequence length
    stats = analysis.describe(lengths)
    print("\nSequence length (aa):")
    print_table(["measure", "value"], [
        ["min", stats["min"]],
        ["median", stats["median"]],
        ["mean", round(stats["mean"], 1)],
        ["max", stats["max"]],
        ["std. deviation", round(stats["std"], 1)],
    ])

    # 3. The same for each order inside the group
    print("\nBy order:")
    by_order = analysis.group_by(rows, 2)
    table = []
    for order in sorted(by_order):
        order_lengths = []
        for row in by_order[order]:
            order_lengths.append(row[3])
        order_stats = analysis.describe(order_lengths)
        table.append([order, order_stats["n"], order_stats["min"], order_stats["median"],
                      round(order_stats["mean"], 1), order_stats["max"]])
    print_table(["order", "records", "min", "median", "mean", "max"], table)

    # 4. How many records have each length, with a text bar
    print("\nLength distribution:")
    counts = analysis.frequencies(lengths)
    max_count = max(counts.values())
    table = []
    for length in sorted(counts):
        table.append([length, counts[length], analysis.bar(counts[length], max_count)])
    print_table(["length", "records", ""], table)

    # 5. Identity to human HBB: Needleman-Wunsch of every record against the reference
    _, reference_rows = query("SELECT sequence FROM proteins WHERE accession = %s", (REFERENCE,))
    reference = reference_rows[0][0]
    similarity = []  # [identity, accession, organism] for every record
    identities = []
    for row in rows:
        result = align.align(reference, row[4])
        similarity.append([result["identity"], row[0], row[1]])
        identities.append(result["identity"])
    similarity.sort()  # lists are sorted by their first value: lowest identity first
    identity_stats = analysis.describe(identities)
    least = similarity[0]
    most = similarity[-1]

    print(f"\nIdentity to human HBB ({REFERENCE}), Needleman-Wunsch, match +1, mismatch -1, gap {align.DEFAULT_GAP}:")
    print(f"  mean {identity_stats['mean']:.1f}%, median {identity_stats['median']:.1f}%, "
          f"min {identity_stats['min']:.1f}%, max {identity_stats['max']:.1f}%")
    print(f"  least similar: {least[1]} ({least[2]}), {least[0]:.1f}%")
    print(f"  most similar:  {most[1]} ({most[2]}), {most[0]:.1f}%")


# ---------- statistics by taxonomy ----------

def cmd_stats(args):
    column = STAT_COLUMNS[args.by]
    _, rows = query(f"SELECT {column}, length, record_type FROM proteins")

    # 1. Sequence length for each taxon
    by_taxon = analysis.group_by(rows, 0)
    table = []
    taxon_names = []
    mean_lengths = []
    for taxon in sorted(by_taxon):
        lengths = []
        for row in by_taxon[taxon]:
            lengths.append(row[1])
        stats = analysis.describe(lengths)
        table.append([taxon, stats["n"], stats["min"], stats["median"], round(stats["mean"], 1),
                      stats["max"], round(stats["std"], 1)])
        taxon_names.append(taxon)
        mean_lengths.append(stats["mean"])
    print(f"Sequence length by {args.by}:")
    print_table([args.by, "records", "min", "median", "mean", "max", "std"], table)

    # 2. Number of records of each type
    print("\nRecords by type:")
    record_types = []
    for row in rows:
        record_types.append(row[2])
    counts = analysis.frequencies(record_types)
    max_count = max(counts.values())
    table = []
    type_names = []
    type_counts = []
    for record_type in sorted(counts):
        table.append([record_type, counts[record_type], analysis.bar(counts[record_type], max_count)])
        type_names.append(record_type)
        type_counts.append(counts[record_type])
    print_table(["record_type", "records", ""], table)

    # 3. Charts drawn from the same numbers
    print("\nCharts saved:")
    for path in save_charts(args.by, taxon_names, mean_lengths, type_names, type_counts):
        print(f"  {path}")


def save_charts(by, taxon_names, mean_lengths, type_names, type_counts):
    """Two bar charts: mean sequence length per taxon and number of records per type. Returns the file paths."""
    import matplotlib  # imported only here, so the other commands start faster
    matplotlib.use("Agg")  # draw into files, no window
    import matplotlib.pyplot as plt

    OUTPUT_DIR.mkdir(exist_ok=True)

    # 1. Mean sequence length per taxon
    plt.figure(figsize=(10, 0.4 * len(taxon_names) + 1.5))
    plt.barh(taxon_names, mean_lengths)
    plt.xlabel("Средна дължина на последователността (аминокиселини)")
    plt.title(f"Mean sequence length by {by}")
    plt.tight_layout()
    length_path = OUTPUT_DIR / f"length_by_{by}.png"
    plt.savefig(length_path, dpi=150)
    plt.close()

    # 2. Number of records per type
    plt.figure(figsize=(10, 0.5 * len(type_names) + 1.5))
    plt.barh(type_names, type_counts)
    plt.xlabel("Брой записи")
    plt.title("Брой записи по тип")
    plt.tight_layout()
    type_path = OUTPUT_DIR / "count_by_type.png"
    plt.savefig(type_path, dpi=150)
    plt.close()

    return [length_path, type_path]


# ---------- alignment ----------

def resolve_sequence(text):
    """An accession from the database or a sequence typed by the user. Returns (label, sequence)."""
    _, rows = query("SELECT accession, organism_latin, sequence FROM proteins WHERE accession ILIKE %s", (text,))
    if rows:
        accession = rows[0][0]
        organism = rows[0][1]
        sequence = rows[0][2]
        return f"{accession} ({organism})", sequence
    return "typed sequence", align.validate(text)


def print_matrix(a, b, F, path):
    """Print the dynamic programming matrix; cells on the traceback path are marked with '*'."""
    header = "      "
    for letter in "-" + b:
        header += f"{letter:>4} "
    print(header)
    for i in range(len(F)):
        if i == 0:
            row_letter = "-"
        else:
            row_letter = a[i - 1]
        line = f"{row_letter:>5} "
        for j in range(len(F[0])):
            if (i, j) in path:
                mark = "*"
            else:
                mark = " "
            line += f"{F[i][j]:>4}{mark}"
        print(line)


def print_alignment(result):
    """Print the alignment: sequence A, the match line, sequence B."""
    print("A  " + result["aligned_a"])
    print("   " + result["match_line"])
    print("B  " + result["aligned_b"])
    print()


def cmd_align(args):
    # 1. Read the two sequences (accession or typed sequence)
    if args.gap < 0:
        print("The gap penalty is given as a positive number, e.g. --gap 2.")
        return 1
    try:
        label_a, a = resolve_sequence(args.a)
        label_b, b = resolve_sequence(args.b)
    except ValueError as error:
        print(f"Invalid sequence: {error}")
        return 1

    # 2. Align
    result = align.align(a, b, args.gap, args.local)

    if args.local:
        method = "Smith-Waterman (local)"
    else:
        method = "Needleman-Wunsch (global)"
    print(f"Method:  {method}, match +1, mismatch -1, linear gap penalty {args.gap}")
    print(f"A:       {label_a}, {len(a)} aa")
    print(f"B:       {label_b}, {len(b)} aa")

    # 3. The dynamic programming matrix, if asked for
    if args.matrix:
        print()
        print("Dynamic programming matrix (* = traceback path):")
        print_matrix(a, b, result["matrix"], result["path"])

    # 4. The alignment and its numbers
    print()
    if result["length"] == 0:
        print("No alignment with a positive score.")
        return
    print_alignment(result)
    print(f"Score:     {result['score']}")
    print(f"Length:    {result['length']}")
    print(f"Identity:  {result['identities']}/{result['length']} ({result['identity']:.1f}%)")
    print(f"Gaps:      {result['gaps']}")
    if args.local:
        print(f"Region:    A {result['start_a']}..{result['end_a']}, B {result['start_b']}..{result['end_b']}")


# ---------- query with a sequence ----------

def cmd_query(args):
    # 1. Read the input: an accession from the database or a typed sequence
    try:
        label, sequence = resolve_sequence(args.sequence)
    except ValueError as error:
        print(f"Invalid sequence: {error}")
        return 1

    _, records = query("SELECT accession, organism_latin, taxon_group, sequence FROM proteins")
    print(f"Query:   {label}, {len(sequence)} aa (match +1, mismatch -1, gap penalty {align.DEFAULT_GAP})")

    # 2. Exact matches: records with exactly the same sequence
    print("\nExact matches:")
    exact = []
    for record in records:
        if record[3] == sequence:
            exact.append([record[0], record[1], record[2]])
    if exact:
        print_table(["accession", "organism", "group"], exact)
    else:
        print("  none")

    # 3. Smith-Waterman score of the query against every record, best first
    hits = []  # [score, accession, organism, group, alignment result]
    for record in records:
        result = align.align(sequence, record[3], local=True)
        hits.append([result["score"], record[0], record[1], record[2], result])
    hits.sort(key=get_score, reverse=True)

    print(f"\nMost similar records (Smith-Waterman, local), top {args.top} of {len(hits)}:")
    table = []
    for rank in range(min(args.top, len(hits))):
        hit = hits[rank]
        table.append([rank + 1, hit[1], hit[2], hit[3], hit[0], f"{hit[4]['identity']:.1f}%"])
    print_table(["#", "accession", "organism", "group", "score", "identity"], table)

    # 4. The best hit in full (A = query, B = record)
    best = hits[0]
    result = best[4]
    print(f"\nBest hit: {best[1]} ({best[2]}), score {best[0]}, identity {result['identity']:.1f}%")
    print(f"Region:   query {result['start_a']}..{result['end_a']}, record {result['start_b']}..{result['end_b']}")
    print()
    print_alignment(result)

    # 5. Differences from human HBB, by global alignment so positions follow the reference numbering
    reference = ""
    for record in records:
        if record[0] == REFERENCE:
            reference = record[3]
    result = align.align(reference, sequence)
    substitutions, deletions, insertions = align.differences(result["aligned_a"], result["aligned_b"])
    print(f"Differences from human HBB ({REFERENCE}), Needleman-Wunsch, identity {result['identity']:.1f}%:")
    print(f"  {len(substitutions)} substitution(s), {deletions} deleted and {insertions} inserted letter(s)")
    for start in range(0, len(substitutions), 12):
        print("  " + ", ".join(substitutions[start:start + 12]))


def get_score(hit):
    """Sort key for the query hits: the alignment score."""
    return hit[0]


# ---------- program start ----------

def main():
    sys.stdout.reconfigure(encoding="utf-8")  # Cyrillic output when redirected to a file on Windows

    parser = argparse.ArgumentParser(description="Hemoglobin protein database (console).")
    commands = parser.add_subparsers(dest="command", required=True)

    p = commands.add_parser("search", help="search proteins by organism, taxonomy, group and length")
    p.add_argument("--organism", help="Latin or common name (partial match), e.g. 'Homo' or 'cattle'")
    p.add_argument("--taxon", help="any taxonomy rank: phylum, class, order, family or genus, e.g. 'Mammalia'")
    p.add_argument("--group", help="taxon group, e.g. 'Плацентни бозайници'")
    p.add_argument("--min-len", type=int, help="minimum sequence length")
    p.add_argument("--max-len", type=int, help="maximum sequence length")

    p = commands.add_parser("show", help="show every field of one protein")
    p.add_argument("accession", help="UniProt accession, e.g. P68871")

    p = commands.add_parser("group", help="analysis of one taxon group")
    p.add_argument("name", help="taxon group (partial match), e.g. 'Плацентни бозайници'")

    p = commands.add_parser("stats", help="statistics by taxonomy + PNG charts in output/")
    p.add_argument("--by", choices=["group", "class", "order"], default="group", help="taxonomy level (default: group)")

    p = commands.add_parser("align", help="align two proteins (Needleman-Wunsch or Smith-Waterman)")
    p.add_argument("a", help="accession from the database (e.g. P68871) or a protein sequence")
    p.add_argument("b", help="accession from the database or a protein sequence")
    p.add_argument("--local", action="store_true", help="local alignment (Smith-Waterman); default is global")
    p.add_argument("--gap", type=int, default=align.DEFAULT_GAP, help=f"linear gap penalty (default {align.DEFAULT_GAP})")
    p.add_argument("--matrix", action="store_true", help="print the dynamic programming matrix")

    p = commands.add_parser("query", help="find the records most similar to a sequence")
    p.add_argument("sequence", help="protein sequence or accession")
    p.add_argument("--top", type=int, default=10, help="number of hits to show (default 10)")

    args = parser.parse_args()
    try:
        if args.command == "search":
            return cmd_search(args)
        elif args.command == "show":
            return cmd_show(args)
        elif args.command == "group":
            return cmd_group(args)
        elif args.command == "stats":
            return cmd_stats(args)
        elif args.command == "align":
            return cmd_align(args)
        elif args.command == "query":
            return cmd_query(args)
    except psycopg.OperationalError as error:
        print(f"Cannot connect to the database: {error}")
        return 1


if __name__ == "__main__":
    sys.exit(main())
