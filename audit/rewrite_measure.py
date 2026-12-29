"""Measurement for the Part 3 final rewrite. Run on a manuscript file; prints the
four quantities the sign-off memo must report, plus the repetition counts the
rewrite is meant to reduce. Definitions are fixed here so before and after are
measured identically.

A sentence "carries a claim with no evidence in the same sentence" when it
contains a claim verb or comparative AND contains no digit, no Figure or Table
reference, and no bracketed citation. This is a screen, not a judgement: it
over-counts sentences whose evidence sits in the next sentence, which is why the
count is reported as a screen and the sentences themselves are listed.
"""
import io, re, sys

CLAIM = re.compile(r"\b(shows?|show|demonstrat\w*|establish\w*|prove[sd]?|indicat\w*|"
                   r"confirm\w*|reveal\w*|more than|less than|larger|smaller|higher|"
                   r"lower|greater|exceeds?|outperform\w*|better|worse|dominat\w*)\b", re.I)
EVID  = re.compile(r"\d|Figure\s*\d|Table\s*\d|\[\d")

def sections(body):
    out, last, name = {}, 0, None
    for m in re.finditer(r"\n#+ ([0-9A-Z][^\n]*)\n", body):
        if name: out[name] = body[last:m.start()]
        name, last = m.group(1), m.end()
    if name: out[name] = body[last:]
    return out

def prose(t):
    """Keep running prose only: drop pipe-table rows, image lines, fenced blocks,
    headings and bold caption leads, which are not sentences and would otherwise
    set the mean sentence length."""
    t = re.sub(r"```.*?```", " ", t, flags=re.S)
    keep = []
    for ln in t.split("\n"):
        st = ln.strip()
        if not st or st.startswith("|") or st.startswith("#") or st.startswith("!["):
            continue
        if st.startswith("**") and st.rstrip().endswith("**"):
            continue
        keep.append(ln)
    return "\n".join(keep)

def sentences(t):
    t = prose(t)
    t = re.sub(r"!\[[^\]]*\]\([^)]*\)", " ", t)
    t = re.sub(r"\s+", " ", t)
    s = re.split(r"(?<=[.!?]) +(?=[A-Z(])", t)
    return [x.strip() for x in s if len(x.split()) >= 4]

def shingles(t, k=10):
    w = re.findall(r"[a-z0-9]+", t.lower())
    return {" ".join(w[i:i+k]) for i in range(len(w)-k+1)}

def main(path):
    s = io.open(path, encoding="utf8").read()
    body = s.split("## References")[0]
    main_txt = body.split("## Supplementary Materials")[0]
    # The table sections sit between Results and Discussion, so the document may
    # not be truncated at the first of them: that would drop sections 4, 5 and 6.
    # Build the sections first, then drop only those that are tables.
    secs = sections(main_txt)
    secs = {k: v for k, v in secs.items() if not k.startswith("Table ")}
    main_txt = "\n\n".join(secs.values())
    assert any(k.startswith("4.") for k in secs), "Discussion missing from the measured text"
    assert any(k.startswith("6.") for k in secs), "Conclusions missing from the measured text"
    meth = sum(len(v.split()) for k, v in secs.items() if k.startswith("2."))
    res  = sum(len(v.split()) for k, v in secs.items() if k.startswith("3."))
    sents = sentences(main_txt)
    lens = sorted(len(x.split()) for x in sents)
    bare = [x for x in sents if CLAIM.search(x) and not EVID.search(x)]

    print("  main text words          %d (prose %d)" % (len(main_txt.split()), len(prose(main_txt).split())))
    print("  sentences                %d" % len(sents))
    print("  mean sentence length     %.1f words" % (sum(lens)/len(lens)))
    print("  median sentence length   %d words" % lens[len(lens)//2])
    print("  Methods words            %d (%.0f%% of Methods+Results)" % (meth, 100*meth/(meth+res)))
    print("  Results words            %d (%.0f%%)" % (res, 100*res/(meth+res)))
    print("  unevidenced-claim screen %d sentences" % len(bare))

    # repetition the rewrite is meant to reduce
    names = list(secs)
    sh = {n: shingles(secs[n]) for n in names}
    runs = 0
    for i, a in enumerate(names):
        for b in names[i+1:]:
            runs += len(sh[a] & sh[b])
    print("  shared 10-word runs      %d (between any two sections)" % runs)
    nums = {}
    for n in names:
        for v in set(re.findall(r"\b\d+\.\d{3,4}\b", secs[n])):
            nums.setdefault(v, set()).add(n)
    many = {v: ss for v, ss in nums.items() if len(ss) >= 3}
    print("  values in 3+ sections    %d" % len(many))
    worst = sorted(many.items(), key=lambda kv: -len(kv[1]))[:5]
    for v, ss in worst:
        print("      %-8s in %d sections" % (v, len(ss)))
    return bare

if __name__ == "__main__":
    bare = main(sys.argv[1])
    if len(sys.argv) > 2 and sys.argv[2] == "--list":
        print("\n  unevidenced-claim screen, sentences:")
        for x in bare: print("    - %s" % x[:150])
