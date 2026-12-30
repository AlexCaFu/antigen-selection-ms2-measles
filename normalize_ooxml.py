#!/usr/bin/env python3
"""Sort rPr and pPr children of a .docx into the ECMA-376 sequence.

Word enforces this order and refuses a file that breaks it; LibreOffice does not,
so a document can render correctly and still be reported as unreadable content.
Sorting is lossless: the same children, in the order the schema requires.
"""
import os, re, shutil, sys, zipfile

RPR = ["rStyle","rFonts","b","bCs","i","iCs","caps","smallCaps","strike","dstrike","outline",
"shadow","emboss","imprint","noProof","snapToGrid","vanish","webHidden","color","spacing","w",
"kern","position","sz","szCs","highlight","u","effect","bdr","shd","fitText","vertAlign","rtl",
"cs","em","lang","eastAsianLayout","specVanish","oMath"]
PPR = ["pStyle","keepNext","keepLines","pageBreakBefore","framePr","widowControl","numPr",
"suppressLineNumbers","pBdr","shd","tabs","suppressAutoHyphens","kinsoku","wordWrap",
"overflowPunct","topLinePunct","autoSpaceDE","autoSpaceDN","bidi","adjustRightInd","snapToGrid",
"spacing","ind","contextualSpacing","mirrorIndents","suppressOverlap","jc","textDirection",
"textAlignment","textboxTightWrap","outlineLvl","divId","cnfStyle","rPr","sectPr","pPrChange"]


STYLE = ["name","aliases","basedOn","next","link","autoRedefine","hidden","uiPriority",
"semiHidden","unhideWhenUsed","qFormat","locked","personal","personalCompose",
"personalReply","rsid","pPr","rPr","tblPr","trPr","tcPr","tblStylePr"]
TBLPR = ["tblStyle","tblpPr","tblOverlap","bidiVisual","tblStyleRowBandSize",
"tblStyleColBandSize","tblW","jc","tblCellSpacing","tblInd","tblBorders","shd",
"tblLayout","tblCellMar","tblLook","tblCaption","tblDescription"]
TCPR = ["cnfStyle","tcW","gridSpan","hMerge","vMerge","tcBorders","shd","noWrap","tcMar",
"textDirection","tcFitText","vAlign","hideMark"]
TRPR = ["cnfStyle","divId","gridBefore","gridAfter","wBefore","wAfter","cantSplit",
"trHeight","tblHeader","tblCellSpacing","jc","hidden"]
LVL = ["start","numFmt","lvlRestart","pStyle","isLgl","suff","lvlText","lvlPicBulletId",
"legacy","lvlJc","pPr","rPr"]
SECTPR = ["headerReference","footerReference","footnotePr","endnotePr","type","pgSz",
"pgMar","paperSrc","pgBorders","lnNumType","pgNumType","cols","formProt","vAlign",
"noEndnote","titlePg","textDirection","bidi","rtlGutter","docGrid","printerSettings"]
ALL_ORDERS = [("rPr",None),("pPr",None),("style",STYLE),("tblPr",TBLPR),("tcPr",TCPR),
              ("trPr",TRPR),("lvl",LVL),("sectPr",SECTPR)]

def sort_children(xml, tag, order):
    """Reorder a property element's children into the schema sequence.

    Handles indented XML, and drops stray text content: these elements have an
    element-only content model, so a loose character such as a stray '>' left by
    a tool is invalid and Word refuses the file over it.
    """
    n = [0]
    ELEM = re.compile(r"<w:([a-zA-Z]+)(?:\s[^>]*?)?/>|<w:([a-zA-Z]+)(?:\s[^>]*?)?>.*?</w:\2>", re.S)
    def one(m):
        inner = m.group(1)
        items, pos, junk = [], 0, False
        for e in ELEM.finditer(inner):
            between = inner[pos:e.start()]
            if between.strip():
                junk = True
            items.append((e.group(0), e.group(1) or e.group(2)))
            pos = e.end()
        if inner[pos:].strip():
            junk = True
        if not items:
            return m.group(0)
        key = lambda it: order.index(it[1]) if it[1] in order else len(order)
        out = sorted(items, key=key)
        open_tag = m.group(0)[:m.group(0).index(">") + 1]
        rebuilt = "%s%s</w:%s>" % (open_tag, "".join(t for t, _ in out), tag)
        if rebuilt == m.group(0):
            return m.group(0)
        n[0] += 1
        return rebuilt
    return ELEM.sub if False else re.sub(r"<w:%s>(.*?)</w:%s>" % (tag, tag), one, xml, flags=re.S), n[0]

def normalize(path):
    tmp = "/tmp/_norm"
    shutil.rmtree(tmp, ignore_errors=True); os.makedirs(tmp)
    with zipfile.ZipFile(path) as z:
        names = z.namelist(); z.extractall(tmp)
    total = 0
    for n in names:
        if not n.endswith(".xml"):
            continue
        fp = os.path.join(tmp, n)
        t = open(fp, encoding="utf-8").read()
        changed = 0
        for tg, od in ALL_ORDERS:
            od = od if od is not None else (RPR if tg == "rPr" else PPR)
            t, c = sort_children(t, tg, od)
            changed += c
        if changed:
            open(fp, "w", encoding="utf-8").write(t)
            total += changed
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        for n in names:
            if not n.endswith("/"):
                z.write(os.path.join(tmp, n), n)
    return total

if __name__ == "__main__":
    for f in sys.argv[1:]:
        print(f"{os.path.basename(f)}: {normalize(f)} elements reordered")
