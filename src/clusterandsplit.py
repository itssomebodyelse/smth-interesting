import argparse
import csv
import json
import random
import shutil
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

from build_amypro_table import Entry

SPLITS = {"train": 0.70, "val": 0.15, "test": 0.15}
WORD_SIZE = ((0.7, 5), (0.6, 4), (0.5, 3), (0.0, 2))

METRICS = {
    "entries": lambda members: len(members),
    "residues": lambda members: sum(len(e.sequence) for e in members),
    "positives": lambda members: sum(len(e.annotated) for e in members),
}

BALANCE = {
    "entries": ("entries",),
    "residues": ("residues",),
    "positives": ("positives",),
    "both": ("residues", "positives"),
}


def write_fasta(entries, path, width=60):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        for entry in entries:
            fh.write(f">{entry.id}\n")
            for start in range(0, len(entry.sequence), width):
                fh.write(entry.sequence[start : start + width] + "\n")
    return path


def run(command, label):
    if shutil.which(command[0]) is None:
        return None
    print(f"running {label}: {' '.join(command)}")
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != 0:
        sys.exit(f"{label} failed:\n{result.stderr.strip()[-2000:]}")
    return result


def cluster_mmseqs(fasta, identity, coverage, cov_mode, workdir):
    prefix = workdir / "clu"
    done = run(
        [
            "mmseqs", "easy-cluster", str(fasta), str(prefix), str(workdir / "tmp"),
            "--min-seq-id", str(identity),
            "-c", str(coverage),
            "--cov-mode", str(cov_mode),
        ],
        "mmseqs",
    )
    return read_tsv(Path(f"{prefix}_cluster.tsv")) if done else None


def cluster_cdhit(fasta, identity, coverage, workdir):
    out = workdir / "clu"
    word = next(size for threshold, size in WORD_SIZE if identity >= threshold)
    done = run(
        [
            "cd-hit", "-i", str(fasta), "-o", str(out),
            "-c", str(identity), "-n", str(word), "-aS", str(coverage), "-d", "0",
        ],
        "cd-hit",
    )
    return read_clstr(Path(f"{out}.clstr")) if done else None


def read_tsv(path):
    clusters = defaultdict(list)
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.strip():
            representative, member = line.split("\t")[:2]
            clusters[representative].append(member)
    return dict(clusters)


def read_clstr(path):
    clusters = {}
    members, representative = [], None
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">Cluster"):
            if members:
                clusters[representative or members[0]] = members
            members, representative = [], None
        elif ">" in line:
            name = line.split(">", 1)[1].split("...")[0].strip()
            members.append(name)
            if line.rstrip().endswith("*"):
                representative = name
    if members:
        clusters[representative or members[0]] = members
    return clusters


def assign_splits(clusters, fractions, seed, stratify, keys):
    rng = random.Random(seed)
    totals = {k: sum(METRICS[k](members) for _, members in clusters) or 1 for k in keys}
    counts = {name: dict.fromkeys(keys, 0) for name in fractions}
    assignment = {}

    def size(members):
        return sum(METRICS[k](members) / totals[k] for k in keys)

    def fullest(name, members):
        return max(
            (counts[name][k] + METRICS[k](members)) / (fractions[name] * totals[k])
            for k in keys
        )

    for stratum in (True, False):
        pool = [(rep, members) for rep, members in clusters if stratify(members) == stratum]
        rng.shuffle(pool)
        for rep, members in sorted(pool, key=lambda c: size(c[1]), reverse=True):
            name = min(fractions, key=lambda n: fullest(n, members))
            assignment[rep] = name
            for k in keys:
                counts[name][k] += METRICS[k](members)
    return assignment


def summarise(clusters, assignment):
    rows = defaultdict(lambda: defaultdict(int))
    for rep, members in clusters:
        row = rows[assignment[rep]]
        row["clusters"] += 1
        for entry in members:
            annotated = entry.annotated
            row["entries"] += 1
            row["prion_entries"] += entry.prion
            row["residues"] += len(entry.sequence)
            row["amyloid_residues"] += len(annotated)
            row["prion_residues"] += len(annotated) if entry.prion else 0
    return [
        {"split": name, **{k: rows[name][k] for k in (
            "clusters", "entries", "prion_entries", "residues",
            "amyloid_residues", "prion_residues")}}
        for name in SPLITS
    ]


def write_csv(path, rows):
    rows = list(rows)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--entries", default="data/interim/amypro_entries.json")
    parser.add_argument("--fasta", default="data/interim/amypro.fasta")
    parser.add_argument("--clusters", help="skip clustering and read this mmseqs .tsv or cd-hit .clstr")
    parser.add_argument("--method", default="auto", choices=["auto", "mmseqs", "cdhit"])
    parser.add_argument("--identity", type=float, default=0.4)
    parser.add_argument("--coverage", type=float, default=0.8)
    parser.add_argument("--cov-mode", type=int, default=0)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--workdir", default="data/interim/clustering")
    parser.add_argument("--keep-unannotated", action="store_true")
    parser.add_argument("--balance", default="both", choices=list(BALANCE))
    parser.add_argument("--splits")
    parser.add_argument("--summary")
    args = parser.parse_args()

    raw = json.loads(Path(args.entries).read_text(encoding="utf-8"))
    entries = {
        e.id: e
        for e in (Entry.parse(item) for item in raw)
        if e.sequence and (args.keep_unannotated or e.spans)
    }
    fasta = write_fasta(entries.values(), args.fasta)
    print(f"wrote {fasta}  ({len(entries)} sequences)")

    workdir = Path(args.workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    if args.clusters:
        path = Path(args.clusters)
        grouped = read_clstr(path) if path.suffix == ".clstr" else read_tsv(path)
    else:
        grouped = None
        if args.method in ("auto", "mmseqs"):
            grouped = cluster_mmseqs(fasta, args.identity, args.coverage, args.cov_mode, workdir)
        if grouped is None and args.method in ("auto", "cdhit"):
            grouped = cluster_cdhit(fasta, args.identity, args.coverage, workdir)
    if grouped is None:
        sys.exit(
            "no clustering tool found. install one:\n"
            "  sudo apt install mmseqs2     # preferred\n"
            "  sudo apt install cd-hit      # fallback\n"
            "or pass a ready cluster file with --clusters"
        )

    missing = {m for members in grouped.values() for m in members} - set(entries)
    if missing:
        sys.exit(f"cluster file names {len(missing)} unknown sequences, e.g. {sorted(missing)[:3]}")
    unclustered = set(entries) - {m for members in grouped.values() for m in members}
    if unclustered:
        grouped.update({name: [name] for name in unclustered})
        print(f"note: {len(unclustered)} sequences were not in the cluster file; kept as singletons")

    clusters = [(rep, [entries[m] for m in members]) for rep, members in grouped.items()]
    assignment = assign_splits(
        clusters, SPLITS, args.seed,
        stratify=lambda members: any(e.prion for e in members),
        keys=BALANCE[args.balance],
    )
    rows = sorted(
        (
            {
                "entry_id": entry.id,
                "cluster": rep,
                "cluster_size": len(members),
                "split": assignment[rep],
                "prion_domain": entry.prion,
                "length": len(entry.sequence),
            }
            for rep, members in clusters
            for entry in members
        ),
        key=lambda row: row["entry_id"],
    )
    summary = summarise(clusters, assignment)

    splits_path = args.splits or f"data/processed/amypro_splits_seed{args.seed}.csv"
    summary_path = args.summary or f"results/split_summary_seed{args.seed}.csv"
    write_csv(splits_path, rows)
    write_csv(summary_path, summary)

    sizes = sorted((len(members) for _, members in clusters), reverse=True)
    print(f"clusters at {args.identity:.0%} identity:  {len(clusters)}  from {len(entries)} sequences")
    print(f"largest clusters:                {sizes[:8]}")
    print(f"singletons:                      {sizes.count(1)}")
    print(f"clusters holding a prion entry:  {sum(any(e.prion for e in m) for _, m in clusters)}")
    print()
    header = ("split", "clusters", "entries", "prion_entries", "residues", "amyloid_residues", "prion_residues")
    print("".join(h.rjust(17) if i else h.ljust(8) for i, h in enumerate(header)))
    for row in summary:
        print("".join(str(row[h]).rjust(17) if i else row[h].ljust(8) for i, h in enumerate(header)))
    print()
    print(f"wrote {splits_path}")
    print(f"wrote {summary_path}")


if __name__ == "__main__":
    main()
