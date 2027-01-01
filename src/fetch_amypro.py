import argparse
import json
import re
import urllib.request
from pathlib import Path

URL = "https://amypro.net/scripts/services.js"


def read_source(source):
    if source.startswith("http"):
        req = urllib.request.Request(
            source, headers={"User-Agent": "prionscan/0.1 (research project)"}
        )
        with urllib.request.urlopen(req, timeout=60) as resp:
            return resp.read().decode("utf-8")
    return Path(source).read_text(encoding="utf-8")


def extract_array(text):
    """Return the text of the list assigned to `this.entries`, brackets included."""
    # The regex skips `this.entries_with_domains`, which comes first in the file.
    m = re.search(r"this\.entries\s*=\s*\[", text)
    if not m:
        raise ValueError("could not find 'this.entries = [' in the source")
    start = m.end() - 1
    depth, quote, escaped = 0, None, False
    for i in range(start, len(text)):
        c = text[i]
        if quote:
            if escaped:
                escaped = False
            elif c == "\\":
                escaped = True
            elif c == quote:
                quote = None
        elif c in "\"'":
            quote = c
        elif c == "[":
            depth += 1
        elif c == "]":
            depth -= 1
            if depth == 0:
                return text[start : i + 1]
    raise ValueError("unbalanced brackets in this.entries")


def parse(js_array):
    try:
        return json.loads(js_array)
    except json.JSONDecodeError:
        # JavaScript allows trailing commas, JSON does not.
        return json.loads(re.sub(r",(\s*[}\]])", r"\1", js_array))


def check_regions(entries):
    """List regions whose stated positions do not match the stated sequence."""
    problems = []
    for e in entries:
        seq = e.get("sequence", "")
        for name, reg in (e.get("regions") or {}).items():
            m = re.fullmatch(r"\s*(\d+)\s*-\s*(\d+)\s*", reg.get("region_indices", ""))
            if not m:
                problems.append((e["entry_id"], name, "positions not readable"))
                continue
            a, b = int(m.group(1)), int(m.group(2))
            if seq[a - 1 : b] != reg.get("region_sequence"):
                problems.append((e["entry_id"], name, f"slice {a}-{b} differs"))
    return problems


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--source", default=URL, help="URL or local path of services.js")
    args = ap.parse_args()

    text = read_source(args.source)
    raw_dir, interim_dir = Path("data/raw"), Path("data/interim")
    raw_dir.mkdir(parents=True, exist_ok=True)
    interim_dir.mkdir(parents=True, exist_ok=True)
    (raw_dir / "amypro_services.js").write_text(text, encoding="utf-8")

    entries = parse(extract_array(text))
    (interim_dir / "amypro_entries.json").write_text(
        json.dumps(entries, indent=2, ensure_ascii=False), encoding="utf-8"
    )

    ids = [e["entry_id"] for e in entries]
    with_region = sum(1 for e in entries if e.get("regions"))
    prion = sum(1 for e in entries if e.get("prion_domain") == "True")
    problems = check_regions(entries)
    print(f"entries: {len(entries)} ({len(set(ids))} unique IDs)")
    print(f"with at least one region: {with_region}")
    print(f"prion_domain == 'True': {prion}")
    print(f"regions that do not match their sequence: {len(problems)}")
    for p in problems[:10]:
        print("  ", *p)


if __name__ == "__main__":
    main()
