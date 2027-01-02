import argparse
import csv
import json
import re
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

SPAN = re.compile(r"\s*(\d+)\s*-\s*(\d+)\s*")
STANDARD_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")

LABELS = {
    "amyloid": lambda e: e.annotated,
    "prion_like": lambda e: e.annotated if e.prion else frozenset(),
}


def text(value):
    if isinstance(value, (list, tuple)):
        return ", ".join(str(item) for item in value if item not in (None, ""))
    return "" if value is None else str(value)


@dataclass(frozen=True)
class Entry:
    id: str
    name: str
    species: str
    uniprot: str
    sequence: str
    prion: bool
    mutated: bool
    spans: tuple

    @classmethod
    def parse(cls, raw):
        sequence = text(raw.get("sequence")).strip().upper()
        spans = tuple(
            (int(m.group(1)), int(m.group(2)))
            for m in (
                SPAN.fullmatch(text(region.get("region_indices")))
                for region in (raw.get("regions") or {}).values()
            )
            if m and 1 <= int(m.group(1)) <= int(m.group(2))
        )
        return cls(
            id=text(raw.get("entry_id")),
            name=text(raw.get("protein_name")),
            species=text(raw.get("species")),
            uniprot=text(raw.get("uniprot_id")).strip(),
            sequence=sequence,
            prion=text(raw.get("prion_domain")).strip().lower() == "true",
            mutated=bool(text(raw.get("mutations")).strip()),
            spans=spans,
        )

    @property
    def annotated(self):
        return frozenset(
            pos
            for start, end in self.spans
            for pos in range(start, min(end, len(self.sequence)) + 1)
        )

    @property
    def group(self):
        return self.uniprot or f"SEQ:{self.sequence}"

    def residues(self):
        marked = {name: rule(self) for name, rule in LABELS.items()}
        for pos, aa in enumerate(self.sequence, start=1):
            yield {
                "entry_id": self.id,
                "uniprot_id": self.uniprot,
                "pos": pos,
                "aa": aa,
                **{name: int(pos in hits) for name, hits in marked.items()},
            }

    def summary(self):
        annotated = self.annotated
        return {
            "entry_id": self.id,
            "protein_name": self.name,
            "species": self.species,
            "uniprot_id": self.uniprot,
            "prion_domain": self.prion,
            "length": len(self.sequence),
            "n_regions": len(self.spans),
            "covered_residues": len(annotated),
            "covered_fraction": round(len(annotated) / len(self.sequence), 3),
            "has_mutations": self.mutated,
            "group": self.group,
        }


def write_csv(path, rows):
    rows = list(rows)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


def report(entries, skipped, dropped, n_residues, label_counts, out_paths):
    annotated = [e for e in entries if e.spans]
    prions = [e for e in entries if e.prion]
    odd = Counter(c for e in entries for c in e.sequence if c not in STANDARD_AA)

    def groups(subset):
        return len({e.group for e in subset})

    print(f"entries read:                      {len(entries) + len(skipped)}  (no sequence: {len(skipped)})")
    print(f"entries with >=1 region:           {len(annotated)}")
    print(f"entries dropped, no region:        {len(dropped)}"
          f"  (of them prion entries: {sum(e.prion for e in dropped)})")
    print(f"residues in the table:             {n_residues}")
    for name, count in label_counts.items():
        share = 100 * count / n_residues if n_residues else 0
        print(f"  {name} = 1:{' ' * max(1, 24 - len(name))}{count}  ({share:.1f}%)")
    print(f"non-standard letters:              {dict(odd) or 'none'}")
    print(f"entries carrying mutations:        {sum(e.mutated for e in entries)}")
    print()
    print("Rough groups (same UniProt ID or identical sequence; NOT the 40% clustering of task 1.2):")
    print(f"  all entries:                     {groups(entries)}")
    print(f"  entries with regions:            {groups(annotated)}")
    print(f"  prion entries with regions:      {groups([e for e in prions if e.spans])}")
    print()
    print(f"Prion-domain entries ({len(prions)}):")
    print(f"{'entry':9}{'name':30}{'species':28}{'len':>5}{'regs':>6}{'cover':>7}  note")
    for e in sorted(prions, key=lambda e: e.id):
        print(
            f"{e.id:9}{e.name[:29]:30}{e.species[:27]:28}"
            f"{len(e.sequence):5d}{len(e.spans):6d}{len(e.annotated) / len(e.sequence):7.2f}"
            f"  {'no region, not usable as a positive' if not e.spans else ''}"
        )
    print()
    for path, count in out_paths:
        print(f"wrote {path}  ({count} rows)")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--entries", default="data/interim/amypro_entries.json")
    parser.add_argument("--residues", default="data/processed/amypro_residues.csv")
    parser.add_argument("--summary", default="results/amypro_entries_summary.csv")
    parser.add_argument("--keep-unannotated", action="store_true")
    args = parser.parse_args()

    raw = json.loads(Path(args.entries).read_text(encoding="utf-8"))
    parsed = [Entry.parse(item) for item in raw]
    entries = [e for e in parsed if e.sequence]
    skipped = [e.id for e in parsed if not e.sequence]

    unannotated = [e for e in entries if not e.spans]
    labelled = entries if args.keep_unannotated else [e for e in entries if e.spans]
    dropped = [] if args.keep_unannotated else unannotated
    rows = [row for e in labelled for row in e.residues()]
    label_counts = {name: sum(row[name] for row in rows) for name in LABELS}

    written = [
        (args.residues, write_csv(args.residues, rows)),
        (args.summary, write_csv(args.summary, (e.summary() for e in entries))),
    ]
    report(entries, skipped, dropped, len(rows), label_counts, written)


if __name__ == "__main__":
    main()
