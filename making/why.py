"""Every sentence a visitor can read that says WHY, and what stands behind it (the rule: test it, cite it, or cut it).
python making/why.py             counts, by section and by proof; ends with 1 while one shown sentence has nothing behind it
python making/why.py --open N    the first N without proof, in the order of the list
python making/why.py --keys FILE writes all keys with their words into a new FILE, to work from
Proof lies in making/why/<section>.json: {key: {"words": first ten signs of the words' sha1, "how": "taken out" | "source" | "cut", "by": script or link, "saw": what changed when the cause was taken out, or what the source says, "written": "before" | "after"}}.
"taken out": the named cause was removed from our own model or drawing and the effect went away; "by" names the command, "saw" the two results. "source": a page somebody opened; "by" is its link. "cut": the page does not show the sentence.
Sentences of README and of the page's own words are in no record: the tester adds them with their "text" under readme/... and page/...; there "cut" means that the sentence is gone from the file, and it is looked up.
"written" says whether the reason stood somewhere before the part was drawn; without a commit that shows it, it is "after", and the page says so. If the words change, the proof falls: the ten signs no longer agree.
Nothing here judges whether a proof is good; somebody who did not write the sentence does that."""
import collections, glob, hashlib, json, os, re, sys
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); J = lambda p: json.load(open(os.path.join(R, p)))
WHY = re.compile(r"\b(because|so that|otherwise|therefore|that is why|or else|since|keeps? .* from)\b", re.I); HOW = ("taken out", "source", "cut")
sign = lambda t: hashlib.sha1(" ".join(t.split()).encode()).hexdigest()[:10]
def sentences():
    out = {}
    for f in sorted(glob.glob(R + "/order/*.json")):
        b = os.path.basename(f)[:-5]; d = json.load(open(f))
        if not isinstance(d, dict): continue
        if b.startswith("mistakes"):
            for m in d.get("mistakes") or d.get("records") or []:
                t = isinstance(m, dict) and (m.get("what_happens") or " ".join(str(m[q]) for q in ("then", "feels") if m.get(q)))      # the knee's nine say it in two fields
                if t: out[f"mistake/{m['id']}"] = (b[9:] or "general", str(t))
            continue
        K = d.get("kinds")
        for k, v in (K.items() if isinstance(K, dict) else ()):
            if v.get("without"): out[f"kind/{b}/{k}/without"] = (b, str(v["without"]))
            if WHY.search(str(v.get("does", ""))): out[f"kind/{b}/{k}/does"] = (b, str(v["does"]))
        for s in d.get("steps") or []:
            if isinstance(s, dict) and s.get("why") and s.get("id"): out[f"step/{s['id']}"] = (b, str(s["why"]))
    L = J("making/limits.json"); rows = L if isinstance(L, list) else next(v for v in L.values() if isinstance(v, list))
    for r in rows:
        if r.get("why it matters"): out["limit/" + sign(r["limit"])] = ("limits", str(r["why it matters"]))
    if os.path.exists(R + "/page/why.json"):                                  # reasons in the page's other texts, listed by its build
        for k, v in J("page/why.json").items(): out[k] = ("page", str(v["words"]))
    return out
def main(a):
    S, P = sentences(), {}
    for f in sorted(glob.glob(R + "/making/why/*.json")): P.update(json.load(open(f)))
    flat = lambda t: " ".join(re.sub(r"[*`_\\]", "", t).split()); free = {"readme": flat(open(R + "/README.md").read()), "page": flat(" ".join(open(f).read() for f in sorted(glob.glob(R + "/page/ui/*") + glob.glob(R + "/page/build/*.mjs"))))}
    for k, p in P.items():                                                    # README's and the page's own sentences: listed by the tester with their text, and looked up where they stand
        if k not in S and k.startswith(("readme/", "page/")) and p.get("text"): S[k] = (k.split("/")[0], p["text"])
    if a[:1] == ["--keys"] and os.path.exists(a[1]): print(a[1], "exists already; choose a new name"); return 2
    if a[:1] == ["--keys"]: json.dump({k: dict(section=s, words=t, sign=sign(t)) for k, (s, t) in S.items()}, open(a[1], "w"), indent=1, ensure_ascii=False); print(len(S), "written"); return 0
    T = collections.defaultdict(collections.Counter); left = []
    for k, (s, t) in S.items():
        p = P.get(k); ok = p and p.get("how") in HOW and (p["how"] == "cut" or (p.get("by") and p.get("saw") and p.get("written") in ("before", "after")))
        w = "nothing behind it" if not p else "proof incomplete" if not ok else "words changed since" if p.get("words") != sign(t) and p["how"] != "cut" else p["how"]; own = k.startswith(("readme/", "page/")) and p and p.get("text"); T[s][w] += 0 if own else 1
        if own:
            here = flat(t) in free[s]; w = "cut, but still written there" if w == "cut" and here else "gone from there: test the new words" if w != "cut" and not here else w; T[s][w] += 1
        if w not in HOW: left.append(k)
    n = 0
    for s in sorted(T): print(f"{s:9}", sum(T[s].values()), dict(T[s]))
    A = sum(T.values(), collections.Counter()); print("all", sum(A.values()), dict(A)); gone = [k for k in P if k not in S]
    if gone: print("proofs for sentences that are gone:", len(gone), gone[:3])
    if a[:1] == ["--open"]:
        for k in left[:int(a[1])]: print(k, "|", S[k][1][:240])
    return 1 if left else 0
if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
