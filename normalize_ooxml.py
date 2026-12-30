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



ENDNOTES_XML = None   # filled from a donor .docx when repair_endnotes is called

def repair_endnotes(path, donor):
    """Add word/endnotes.xml when settings.xml declares endnote separators without it.

    A settings.xml carrying <w:endnotePr> tells Word to resolve the separator
    endnotes -1 and 0 from word/endnotes.xml. If that part is absent, Word reports
    the file as having unreadable content and offers to recover it. LibreOffice
    ignores the dangling declaration, so the document renders correctly and every
    structural check passes while the file still will not open in Word.
    """
    import shutil, tempfile
    with zipfile.ZipFile(path) as z:
        names = z.namelist()
        if "word/settings.xml" not in names:
            return 0
        if "<w:endnotePr>" not in z.read("word/settings.xml").decode("utf-8", "replace"):
            return 0
        if "word/endnotes.xml" in names:
            return 0
    tmp = tempfile.mkdtemp()
    with zipfile.ZipFile(path) as z:
        z.extractall(tmp)
    with zipfile.ZipFile(donor) as dz:
        open(os.path.join(tmp, "word", "endnotes.xml"), "wb").write(dz.read("word/endnotes.xml"))
    ctp = os.path.join(tmp, "[Content_Types].xml")
    ct = open(ctp, encoding="utf-8").read()
    if "endnotes.xml" not in ct:
        ct = ct.replace("</Types>",
            '<Override PartName="/word/endnotes.xml" ContentType="application/vnd.'
            'openxmlformats-officedocument.wordprocessingml.endnotes+xml"/></Types>', 1)
        open(ctp, "w", encoding="utf-8").write(ct)
    rp = os.path.join(tmp, "word", "_rels", "document.xml.rels")
    rl = open(rp, encoding="utf-8").read()
    if "endnotes.xml" not in rl:
        nxt = max(int(n) for n in re.findall(r'Id="rId(\d+)"', rl)) + 1
        rl = rl.replace("</Relationships>",
            '<Relationship Id="rId%d" Type="http://schemas.openxmlformats.org/'
            'officeDocument/2006/relationships/endnotes" Target="endnotes.xml"/>'
            "</Relationships>" % nxt, 1)
        open(rp, "w", encoding="utf-8").write(rl)
    names = names + ["word/endnotes.xml"]
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        for n in names:
            if not n.endswith("/"):
                z.write(os.path.join(tmp, n), n)
    shutil.rmtree(tmp, ignore_errors=True)
    return 1

if __name__ == "__main__":
    for f in sys.argv[1:]:
        print(f"{os.path.basename(f)}: {normalize(f)} elements reordered")
