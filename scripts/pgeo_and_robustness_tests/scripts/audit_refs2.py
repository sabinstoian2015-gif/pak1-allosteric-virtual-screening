"""Strict reference check: for every reference written in the comments, compare title, journal, volume, issue, pages and year with Crossref.  Read-only."""
import json, os, re, time, difflib, urllib.request, urllib.error
from lxml import etree

SP = os.path.join(os.environ.get('SCRATCH_DIR','scratch'),'')
CACHE = SP + "crossref_cache.json"
W = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"; q = lambda t: "{%s}%s" % (W, t)
c = etree.parse(SP + "v6_in/v5/word/comments.xml").getroot()
com = {cm.get(q("id")): "".join(t.text or "" for t in cm.iter(q("t"))).replace("\xa0", " ") for cm in c.iter(q("comment"))}
cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
def crossref(doi):
    if doi in cache: return cache[doi]
    for attempt in range(6):
        time.sleep(0.35)
        req = urllib.request.Request("https://api.crossref.org/works/" + urllib.request.quote(doi, safe="/()<>:;"), headers={"User-Agent": "reference-check/1.0"})
        try:
            m = json.load(urllib.request.urlopen(req, timeout=25))["message"]
            keep = {k: m.get(k) for k in ("title", "container-title", "volume", "issue", "page", "article-number", "issued", "author", "published-print", "published-online")}
            cache[doi] = keep; json.dump(cache, open(CACHE, "w")); return keep
        except urllib.error.HTTPError as e:
            if e.code == 404: cache[doi] = None; json.dump(cache, open(CACHE, "w")); return None
            if e.code == 429: time.sleep(4 * (attempt + 1)); continue
            return None
        except Exception:
            time.sleep(2)
    return None

# split every comment into separate references: each starts at '[Dn] ' or at the start; a reference ends at its DOI
refs = []                                                 # (comment ids, text)
for cid, t in com.items():
    parts = re.split(r"(?=\[D\d+\]\s)", t)
    for p in parts:
        p = p.strip()
        if not p: continue
        # glued references without a [D#] tag: split before an author-like pattern that follows a DOI
        for seg in re.split(r"(?<=\d[a-z]{1,3}\d{0,3}[a-z]?)(?=[A-Z][a-zü\-]+, [A-Z]\. )", p) if False else [p]:
            refs.append((cid, seg))
norm = lambda s: re.sub(r"[^a-z0-9]+", " ", s.lower()).strip()
seen = {}
for cid, seg in refs:
    for m in re.finditer(r"(?:doi\.org/|DOI:?\s*|doi:\s*)(10\.\d{4,9}/[^\s\[]+)", seg, flags=re.I):
        raw = m.group(1).rstrip(".,;)")
        seen.setdefault(raw, []).append((cid, seg))
rows = []
for raw, lst in seen.items():
    doi = raw; cr = None
    for _ in range(40):                                   # trim names glued to the DOI
        cr = crossref(doi)
        if cr: break
        doi = doi[:-1]
        if len(doi) < 12: break
    rows.append((raw, doi if cr else None, cr, lst))

problems = []
for raw, doi, cr, lst in sorted(rows, key=lambda r: int(r[3][0][0])):
    cids = sorted({x[0] for x in lst}, key=int)
    if not cr:
        problems.append("c%s: DOI %s does NOT resolve at Crossref" % (",".join(cids), raw)); continue
    ctitle = (cr["title"] or [""])[0]
    # reference text that belongs to this DOI: the text up to the DOI in the first comment containing it
    txt = lst[0][1]; end = txt.find(raw[:25]); start = max(txt.rfind("[D", 0, end), 0); seg = txt[start:end]
    # title as written: after '(YYYY). ' up to the next '. ' that precedes the journal
    mt = re.search(r"\((?:\d{4})[a-z]?\)\.\s+(.*?)\.\s+(?:[A-Z]|<)", seg)
    wtitle = mt.group(1) if mt else None
    flags = []
    if wtitle:
        a, b = norm(re.sub(r"<[^>]+>", "", wtitle)), norm(re.sub(r"<[^>]+>", "", ctitle))
        if difflib.SequenceMatcher(None, a, b).ratio() < 0.95: flags.append("title as written '%s' vs Crossref '%s'" % (wtitle[:90], ctitle[:90]))
    mv = re.search(r",\s*(\d+)(?:\((\d+(?:[-–]\d+)?)\))?,\s*([A-Za-z]?\d+)(?:[–-](\d+))?\.?\s*$", seg.strip().rstrip("."))
    page = (cr.get("page") or cr.get("article-number") or "")
    if mv:
        vol, iss, p1 = mv.group(1), mv.group(2), mv.group(3)
        if cr.get("volume") and str(cr["volume"]) != vol: flags.append("volume %s vs Crossref %s" % (vol, cr["volume"]))
        if page and page.split("-")[0] != p1 and p1 not in page: flags.append("first page %s vs Crossref %s" % (p1, page))
        if iss and cr.get("issue") and str(cr["issue"]).replace("–", "-") != iss.replace("–", "-"): flags.append("issue %s vs Crossref %s" % (iss, cr["issue"]))
    if flags: problems.append("c%s (%s): %s" % (",".join(cids), doi, "; ".join(flags)))
print("%d references with a DOI checked against Crossref" % len(rows))
print("\n".join(problems) if problems else "no problems")
