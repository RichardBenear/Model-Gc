#!/usr/bin/env python3
"""Build RESEARCH_CATALOG.csv from the committed study records, and check it.

One row per study record: every result note or README under results/ (EX-GC studies, their stages and
the EX-GC159 analytical pieces), plus the extra rows in catalog/annotations.csv (studies that were planned,
deferred or aborted and so have no note), and publication metadata from catalog/publications.csv. Most columns are read from the records themselves, so the
catalog cannot drift from them:

  id, series, area, date, owner, status, title, finding   - read from the note
  tags                                                     - from catalog/vocabulary.csv (regex -> tag)
  report, plan, code, reviews                              - found by file name
  question, limitations, related, keywords, see_also       - written by hand in catalog/annotations.csv

A value in catalog/annotations.csv overrides the extracted value. Keep corrections there, never in the
generated CSV.

Usage:
  python tools/build_catalog.py           # rebuild RESEARCH_CATALOG.csv
  python tools/build_catalog.py --check   # exit 1 if the catalog is stale, a results folder has no row,
                                          # an id is duplicated, or a link points at a missing file
  python tools/build_catalog.py --search "graviton mass" [more terms]   # quick search (all terms must match)
"""
import csv
import io
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "RESEARCH_CATALOG.csv"
VOCAB = ROOT / "catalog" / "vocabulary.csv"
ANNOT = ROOT / "catalog" / "annotations.csv"

COLUMNS = ["id", "series", "area", "date", "owner", "status", "title", "question", "finding", "limitations",
           "tags", "keywords", "related", "report", "plan", "code", "reviews"]

# Files under results/ that are not study records in their own right.
SKIP_NAMES = {"PLAN.md", "ADDENDUM.md", "raw_manifest.md", "part_runs.md"}

# Research areas by series number. Edit here if the boundaries are revised.
AREAS = [
    (0, 0, "Lineage from Model G (sourcing, inverse square)"),
    (1, 4, "Gc particles: action-reaction, inertia, universality"),
    (5, 16, "Spin-like topology and lattice knots"),
    (17, 25, "Inertia, drag and the rest frame"),
    (26, 33, "Skyrme-Nordstrom reference model"),
    (34, 35, "Shared lattice geometry (lapse, shift, Regge, Y1)"),
    (36, 36, "Rule catalogue and causal invariance (CRR)"),
    (37, 83, "Gravity as event counting"),
    (84, 121, "Counted vacuum (CVM): induced gravity"),
    (122, 122, "Causal dynamical triangulations"),
    (123, 135, "CVM tensor sector, constraints and dynamics"),
    (136, 146, "Random (Poisson-Delaunay) substrate"),
    (147, 158, "Scale and continuum convergence"),
    (159, 159, "Analytical programme (entanglement, stress, mass)"),
    (211, 225, "Fixed population and ring symmetry"),
    (226, 226, "Common vacuum and gravitational sourcing"),
    (236, 237, "Spatial geometry from microscopic correlations"),
    (238, 238, "Stationary action and adaptive connections"),
    (160, 999, "Torsion and uniform-shear refinements"),
]


def git_files(prefix):
    out = subprocess.run(["git", "ls-files", prefix], cwd=ROOT, capture_output=True, text=True, check=True)
    return [l for l in out.stdout.splitlines() if l]


def series_of(path):
    """Series label (EX-GC137, EX010, MG195) from the top results folder."""
    top = path.split("/")[1] if not path.startswith("docs/lineage/") else Path(path).name
    m = re.match(r"(EX-GC\d+)", top)
    if m:
        return m.group(1)
    m = re.match(r"(EX\d+|MG\d+)", top)
    return m.group(1) if m else top


def series_number(series):
    m = re.match(r"EX-GC(\d+)", series)
    return int(m.group(1)) if m else 0


def area_of(series):
    n = series_number(series)
    for lo, hi, name in AREAS:
        if lo <= n <= hi:
            return name
    return ""


def record_id(path):
    p = Path(path)
    if path.startswith("docs/EX-GC"):
        return series_of(path)
    parts = p.parts  # results/<top>/...
    if path.startswith("docs/lineage/"):
        return p.stem.replace("_note", "")
    if p.name == "README.md":
        if len(parts) == 3:
            return parts[1]
        return parts[1] + "-" + "-".join(parts[2:-1])
    stem = p.stem
    for suf in ("_note", "_results"):
        if stem.endswith(suf):
            stem = stem[: -len(suf)]
    if not re.match(r"(EX|MG)", stem):
        return series_of(path) + "-" + stem
    return stem.replace("_", "-")


MONTHS = {m: i for i, m in enumerate(["january", "february", "march", "april", "may", "june", "july", "august",
                                      "september", "october", "november", "december"], 1)}


def find_date(text):
    head = text[:1500]
    m = re.search(r"(20\d\d-\d\d-\d\d)", head)
    m2 = re.search(r"(\d{1,2}) (January|February|March|April|May|June|July|August|September|October|November|"
                   r"December) (20\d\d)", head)
    cands = []
    if m:
        cands.append((m.start(), m.group(1)))
    if m2:
        cands.append((m2.start(), f"{m2.group(3)}-{MONTHS[m2.group(2).lower()]:02d}-{int(m2.group(1)):02d}"))
    return min(cands)[1] if cands else ""


def find_owner(text):
    head = text[:900]
    who = []
    if re.search(r"\bClaude\b", head):
        who.append("Claude")
    if re.search(r"\b(Codex|ChatGPT)\b", head):
        who.append("ChatGPT/Codex")
    return "; ".join(who)


def find_status(text):
    low = text[:2500].lower()
    m = re.search(r"pi closed[^\n]{0,40}?(20\d\d-\d\d-\d\d)", low)
    if m:
        return "PI CLOSED " + m.group(1)
    if "pi closed" in low:
        return "PI CLOSED"
    if "aborted" in low:
        return "aborted (see note)"
    if "closure pending" in low or "pi closure pending" in low:
        return "closure pending (per note)"
    return ""


def clean(s):
    s = re.sub(r"\[([^\]]+)\]\([^)]+\)", r"\1", s)  # links -> text
    s = re.sub(r"[*`]+", "", s)
    s = re.sub(r"(?<![A-Za-z0-9])_|_(?![A-Za-z0-9])", "", s)  # _emphasis_ but keep snake_case names
    s = re.sub(r"\s+", " ", s).strip()
    return s


def shorten(s, limit=420):
    if len(s) <= limit:
        return s
    cut = s[:limit]
    k = max(cut.rfind(". "), cut.rfind("; "))
    if k > 120:
        return cut[: k + 1]
    return cut.rsplit(" ", 1)[0] + " ..."


def find_title(text):
    for line in text.splitlines():
        if line.startswith("# "):
            return clean(line[2:])
    return ""


SECTION_WORDS = ("conclusion", "answer", "result", "summary", "verdict", "outcome", "bottom line", "short answer",
                 "headline", "what we found", "finding")


def paragraphs(lines):
    buf = []
    for line in lines:
        if line.startswith("#"):
            if buf:
                yield buf
            buf = []
            yield None
            continue
        if not line.strip():
            if buf:
                yield buf
                buf = []
            continue
        buf.append(line)
    if buf:
        yield buf


def weak(s):
    return (len(s) < 80 or s.startswith("(") or s.upper().startswith("PI CLOSED") or s.endswith(":")
            or re.match(r"^(Status|Plan|Code|Records?|Run|Cost|Date)\b", s) is not None)


def find_finding(text):
    lines = text.splitlines()
    # 1. first paragraph of a Conclusion / Answer / Result style section
    for i, line in enumerate(lines):
        if line.startswith("## ") and any(w in line.lower() for w in SECTION_WORDS):
            for para in paragraphs(lines[i + 1:]):
                if para is None:
                    break
                if para[0].lstrip().startswith("|"):
                    continue
                c = clean(" ".join(para)).lstrip("- ")
                if weak(c):
                    continue
                return shorten(c)
    # 2. first bold-led paragraph after the title block
    body = lines[1:]
    for para in paragraphs(body):
        if para is None:
            continue
        joined = " ".join(para)
        if joined.lstrip().startswith("**") and not weak(clean(joined)):
            return shorten(clean(joined))
    # 3. first prose paragraph that is not header metadata
    for para in paragraphs(body):
        if para is None or para[0].lstrip().startswith("|"):
            continue
        joined = clean(" ".join(para))
        if not weak(joined) and not re.match(r"^(\d{1,2} \w+ 20\d\d|20\d\d-\d\d-\d\d|CVM, our construction)", joined):
            return shorten(joined)
    return ""


def closures_from_logs():
    """Map study id -> 'PI CLOSED <date>' from explore/LOG.md table rows and LOG/HANDOFF headings."""
    found = {}
    for name in ("explore/LOG.md", "HANDOFF.md", "archive/HANDOFF_to_2026-12-21.md",
                 "archive/explore_LOG_to_2026-12-21.md"):
        p = ROOT / name
        if not p.exists():
            continue
        for line in p.read_text(encoding="utf-8", errors="replace").splitlines():
            m = re.search(r"PI CLOSED[^0-9\n]{0,20}(20\d\d-\d\d-\d\d)", line)
            if not m:
                continue
            if line.startswith("|"):
                cells = [c.strip() for c in line.split("|")]
                ids = [cells[2]] if len(cells) > 2 else []
            elif line.startswith("#"):
                ids = re.findall(r"EX-GC\d+[A-Za-z0-9]*", line.split("PI CLOSED")[0])
            else:
                continue
            for i in ids:
                i = i.replace("/", "").split(" ")[0]
                found.setdefault(i, f"PI CLOSED {m.group(1)} (per log)")
    return found


def load_vocab():
    vocab = []
    with open(VOCAB, newline="", encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            vocab.append((row["tag"], re.compile(row["pattern"], re.I)))
    return vocab


def load_annotations():
    rows = {}
    for source in (ANNOT, ANNOT.with_name("publications.csv")):
        if not source.exists():
            continue
        with open(source, newline="", encoding="utf-8-sig") as f:
            for row in csv.DictReader(f):
                rid = row["id"].strip()
                if rid in rows:
                    raise SystemExit(f"duplicate id in annotations: {rid}")
                rows[rid] = {k: (v or "").strip() for k, v in row.items()}
    return rows


def links_for(series, rid, all_spec, all_src, all_review):
    num = series_number(series)
    plan = []
    code = []
    reviews = []
    sub = ""
    if num:
        key = rid.split("-")[1] if rid.startswith("EX-GC") else ""
        # plans: spec/EX-GC137_plan.md, spec/EX-GC137A_plan.md ...
        pat = re.compile(rf"^spec/EX-GC{num}(?![0-9])[^/]*\.md$")
        plan = [p for p in all_spec if pat.match(p)]
        sub = re.match(r"EX-GC(\d+[A-Za-z]*\d*)", rid)
        sub = sub.group(1) if sub else ""
        if sub and sub != str(num):
            exact = [p for p in plan if re.match(rf"^spec/EX-GC{sub}(?![0-9A-Za-z])", p)]
            if exact:
                plan = exact
        cpat = re.compile(rf"^src/exgc0*{num}(?![0-9])[a-z0-9_]*\.(py|cpp|js|sh)$", re.I)
        code = [p for p in all_src if cpat.match(p)]
        if sub and sub != str(num):
            exact = [p for p in code if re.match(rf"^src/exgc{sub.lower()}(?![0-9a-z])", p)]
            if exact:
                code = exact
        rpat = re.compile(rf"EX-GC(\d+[A-Za-z]*)?[-_]?.*")
        for r in all_review:
            name = Path(r).name
            if name.startswith("Model_Gc_") and "GC001-GC225" in name:
                continue  # Programme-wide index and review are not specific to GC01.
            nums = [int(x) for x in re.findall(r"(?:EX-GC|GC|-|_)(\d{2,3})(?=[A-Za-z_-]|$)", name)]
            m = re.match(r"(?:EX-)?GC(\d+)[A-Za-z]*-(\d+)", name)  # ranges like EX-GC95-103
            if m and int(m.group(1)) < int(m.group(2)) and int(m.group(1)) <= num <= int(m.group(2)):
                reviews.append(r)
            elif num in nums:
                reviews.append(r)
    reviews = sorted(set(reviews))
    if sub and sub != str(num):
        exact = [r for r in reviews if re.search(rf"{sub}(?![0-9])", Path(r).name)
                 or re.search(rf"{num}[A-Z]*{sub[len(str(num)):]}[A-Z]*_", Path(r).name)]
        if exact:
            reviews = exact
    return plan, code, reviews


def tags_for(text, vocab, headline=None):
    """A tag applies if it matches the headline (title + finding) or appears at least 3 times in the text."""
    if headline is None:
        return sorted({tag for tag, rx in vocab if rx.search(text)})
    return sorted({tag for tag, rx in vocab if rx.search(headline) or len(rx.findall(text)) >= 3})


def build():
    vocab = load_vocab()
    annot = load_annotations()
    files = [p for p in git_files("results") if p.endswith(".md") and Path(p).name not in SKIP_NAMES
             and "/dev" not in p]
    files += [p for p in git_files("docs/lineage") if p.endswith("_note.md")]
    files.append("docs/EX-GC62_lambda4_counting.md")
    result_files = set(git_files("results"))
    all_spec = git_files("spec")
    all_src = git_files("src")
    all_review = [p for p in git_files("review") if p.endswith(".md")]
    closures = closures_from_logs()
    rows = {}
    for path in sorted(files, key=lambda p: (series_number(series_of(p)), p)):
        text = (ROOT / path).read_text(encoding="utf-8", errors="replace")
        rid = record_id(path)
        if rid in rows:
            rid = rid + "-" + Path(path).stem
        series = series_of(path)
        title, finding = find_title(text), find_finding(text)
        plan, code, reviews = links_for(series, rid, all_spec, all_src, all_review)
        folder = Path(path).parent.as_posix()
        local_plan = folder + "/PLAN.md"
        if local_plan in result_files:
            plan = [local_plan]
        if series == "EX-GC159":
            stage = re.search(r"GC159-(P[0-9]+[a-d]?)\b", title)
            prefix = "src/exgc159" + stage[1].lower() if stage else ""
            code = [x for x in all_src if prefix and re.fullmatch(prefix + r"(?:_\w+)?\.py", x)]
        if path.startswith("results/"):
            local = sorted(x for x in result_files if x.endswith((".py", ".js", ".cpp", ".sh")) and x.rsplit("/", 1)[0] == folder)
            code = local + [x for x in code if x not in local]
        rows[rid] = {
            "id": rid, "series": series, "area": area_of(series), "date": find_date(text),
            "owner": find_owner(text), "status": find_status(text), "title": title,
            "question": "", "finding": finding, "limitations": "",
            "tags": "; ".join(tags_for(text, vocab, title + " " + finding)), "keywords": "", "related": "",
            "report": path, "plan": "; ".join(plan), "code": "; ".join(code[:8]) + (" ..." if len(code) > 8 else ""),
            "reviews": "; ".join(reviews),
        }
    for rid, r in rows.items():
        if not r["status"]:
            r["status"] = closures.get(rid, closures.get(r["series"], ""))
    for rid, a in annot.items():
        if rid not in rows:
            series = a.get("series") or re.match(r"(EX-GC\d+|EX\d+|MG\d+)", rid).group(1)
            rows[rid] = {c: "" for c in COLUMNS}
            rows[rid].update({"id": rid, "series": series, "area": area_of(series)})
            plan, code, reviews = links_for(series, rid, all_spec, all_src, all_review)
            rows[rid].update({"plan": "; ".join(plan), "code": "; ".join(code[:8]), "reviews": "; ".join(reviews)})
        for k, v in a.items():
            if k in COLUMNS and k != "id" and v:
                rows[rid][k] = v
        if a.get("keywords"):
            text = " ".join(rows[rid].get(c, "") for c in ("title", "question", "finding", "keywords"))
            extra = set(filter(None, rows[rid]["tags"].split("; "))) | set(tags_for(text, vocab))
            rows[rid]["tags"] = "; ".join(sorted(extra))
    for r in rows.values():
        if not r["status"]:
            r["status"] = "open or not recorded (check note; add to catalog/annotations.csv)"
    ordered = sorted(rows.values(), key=lambda r: (series_number(r["series"]), r["series"], r["id"]))
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=COLUMNS, lineterminator="\n")
    w.writeheader()
    for r in ordered:
        w.writerow(r)
    return buf.getvalue(), ordered


def check(text, ordered):
    problems = []
    current = OUT.read_text(encoding="utf-8-sig").replace("\r\n", "\n") if OUT.exists() else None
    if current != text:
        problems.append("RESEARCH_CATALOG.csv is stale: run python tools/build_catalog.py and commit the result")
    tops = {p.split("/")[1] for p in git_files("results")}
    covered = {r["series"] for r in ordered} | {r["report"].split("/")[1] for r in ordered if r["report"]}
    for t in sorted(tops):
        s = series_of("results/" + t + "/x")
        if t not in covered and s not in covered:
            problems.append(f"results/{t} has no catalog row (add a note, or a row in catalog/annotations.csv)")
    nums = {series_number(r["series"]) for r in ordered}
    for n in range(1, max(nums) + 1):
        if n not in nums:
            problems.append(f"EX-GC{n:02d} has no catalog row (paper-only work needs an index entry too)")
    ids = [r["id"] for r in ordered]
    for d in sorted({i for i in ids if ids.count(i) > 1}):
        problems.append(f"duplicate id {d}")
    tracked = set(git_files("."))
    for r in ordered:
        for col in ("report", "plan", "code", "reviews"):
            for p in filter(None, (x.strip() for x in r[col].split(";"))):
                if p.removesuffix(" ...") not in tracked:
                    problems.append(f"{r['id']}: {col} link missing: {p}")
        if not r["finding"]:
            problems.append(f"{r['id']}: no finding (add one in catalog/annotations.csv)")
    return problems


def search(terms):
    with open(OUT, newline="", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    def normalize(s):
        return re.sub("relabel(l?)ing", "relabelling", s.casefold()).replace("-", " ")
    rx = [re.compile(r"\b" + re.escape(normalize(t)), re.I) for t in terms]  # word start: "torsion" not "distortion"
    for r in rows:
        blob = normalize(" ".join(r.values()))
        if all(x.search(blob) for x in rx):
            print(f"{r['id']:<22} {r['status'][:22]:<22} {(r['title'] or r['question'] or r['finding'])[:90]}")
            print(f"{'':<22} {r['report']}")


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--search":
        search(sys.argv[2:])
        return
    text, ordered = build()
    if len(sys.argv) > 1 and sys.argv[1] == "--check":
        problems = check(text, ordered)
        for p in problems:
            print("CATALOG:", p)
        print(f"{len(ordered)} rows, {len(problems)} problems")
        sys.exit(1 if problems else 0)
    # utf-8-sig so that Excel shows symbols (mu, en dashes) correctly; newline="\n" for identical bytes on Windows
    with open(OUT, "w", encoding="utf-8-sig", newline="\n") as f:
        f.write(text)
    print(f"wrote {OUT.name}: {len(ordered)} rows")


if __name__ == "__main__":
    main()
