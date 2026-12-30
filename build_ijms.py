#!/usr/bin/env python3
"""Build the IJMS submission .docx from ms.md against the journal template.

Reproduces the MDPI style mapping and repairs the OOXML artifacts pandoc leaves.
Run:  python3 build_ijms.py ms.md ms_ijms_SUBMIT.docx
"""
import re, shutil, subprocess, sys, zipfile, os

SRC  = sys.argv[1] if len(sys.argv) > 1 else "ms.md"
OUT  = sys.argv[2] if len(sys.argv) > 2 else "ms_ijms_SUBMIT.docx"
TMPL = "template.docx"
WORK = "_build"

# 1. pandoc
raw = "_raw.docx"
subprocess.run(["pandoc", SRC, "-o", raw, "--reference-doc", TMPL], check=True)

# 2. unpack (not unzip: never restore symlinks from a docx)
if os.path.isdir(WORK): shutil.rmtree(WORK)
os.makedirs(WORK)
with zipfile.ZipFile(raw) as z: z.extractall(WORK)
doc = os.path.join(WORK, "word", "document.xml")
xml = open(doc, encoding="utf-8").read()

# 3. style remap, against the structure the template itself prescribes.
# The template's own document.xml gives the intended style for each element:
#   MDPI11articletype  article type line        MDPI12title       title
#   MDPI13authornames  author list              MDPI16affiliation affiliations and correspondence
#   MDPI17abstract     abstract                 MDPI18keywords    keywords
#   MDPI19line         the rule under keywords  MDPI21/22/23      headings 1, 2, 3
#   MDPI31text         body, indented           MDPI32textnoindent body, first after a heading
#   MDPI52figure       the paragraph holding a figure
#   MDPI51figurecaption / MDPI41tablecaption    captions
#   MDPI42tablebody    every paragraph inside a table
#   MDPI62backmatter   the declarations block   MDPI81references  the reference entries
# pandoc emits <w:pStyle w:val="X" /> WITH a space before the slash.
BACKMATTER = ("Supplementary Materials:", "Author Contributions:", "Funding:",
              "Institutional Review Board Statement:", "Informed Consent Statement:",
              "Data Availability Statement:", "Acknowledgments:", "Conflicts of Interest:")

def style_of(para):
    m = re.search(r'<w:pStyle w:val="([^"]+)"', para)
    return m.group(1) if m else None

def set_style(para, new_style):
    if re.search(r'<w:pStyle w:val="[^"]+"\s*/>', para):
        return re.sub(r'<w:pStyle w:val="[^"]+"\s*/>', '<w:pStyle w:val="%s" />' % new_style, para, count=1)
    if "<w:pPr>" in para:
        return para.replace("<w:pPr>", '<w:pPr><w:pStyle w:val="%s" />' % new_style, 1)
    return para.replace("<w:p>", '<w:p><w:pPr><w:pStyle w:val="%s" /></w:pPr>' % new_style, 1) \
        if para.startswith("<w:p>") else re.sub(r'(<w:p\b[^>]*>)', r'\1<w:pPr><w:pStyle w:val="%s" /></w:pPr>' % new_style, para, count=1)

def text_of(para):
    return "".join(re.findall(r"<w:t[^>]*>([^<]*)</w:t>", para)).strip()

body_m = re.search(r"<w:body>(.*)</w:body>", xml, re.S)
body = body_m.group(1)
tbl_spans = [m.span() for m in re.finditer(r"<w:tbl>.*?</w:tbl>", body, re.S)]
in_tbl = lambda pos: any(a <= pos < b for a, b in tbl_spans)

paras = list(re.finditer(r"<w:p\b[^>]*>(?:(?!</w:p>).)*?</w:p>", body, re.S))
# locate the landmarks
idx_title = next(i for i, m in enumerate(paras) if style_of(m.group(0)) == "Heading1")
idx_refs = next((i for i, m in enumerate(paras)
                 if text_of(m.group(0)).strip().lower() == "references"), len(paras))
seen_abstract = False
report = {}
edits = []
for i, m in enumerate(paras):
    para, pos, cur = m.group(0), m.start(), style_of(m.group(0))
    t = text_of(para)
    new_style = None
    if in_tbl(pos):
        new_style = "MDPI42tablebody"
    elif i > idx_refs and cur in (None, "BodyText", "FirstParagraph", "Compact"):
        new_style = "MDPI81references"
    elif cur == "Heading1":
        new_style = "MDPI12title"
    elif i == idx_title + 1:
        new_style = "MDPI13authornames"
    elif cur == "Compact":
        new_style = "MDPI16affiliation"
    elif t.startswith("\u2020 These authors") or t.startswith("* Correspondence"):
        new_style = "MDPI16affiliation"
    elif t == "Abstract" or (not seen_abstract and cur in ("BodyText","FirstParagraph") and i > idx_title and i < idx_title + 20 and len(t) > 300):
        new_style = "MDPI17abstract"
        if t != "Abstract": seen_abstract = True
    elif t.startswith("Keywords:"):
        new_style = "MDPI18keywords"
    elif any(t.startswith(b) for b in BACKMATTER):
        new_style = "MDPI62backmatter"
    elif "<w:drawing>" in para or "graphicData" in para:
        new_style = "MDPI52figure"
    elif re.match(r"\s*Figure\s*\d+[a-d]?\.", t):
        new_style = "MDPI51figurecaption"
    elif re.match(r"\s*Table\s*\d+\.", t):
        new_style = "MDPI41tablecaption"
    elif cur == "Heading2":
        new_style = "MDPI21heading1"
    elif cur == "Heading3":
        new_style = "MDPI22heading2"
    elif cur == "Heading4":
        new_style = "MDPI23heading3"
    elif cur == "FirstParagraph":
        new_style = "MDPI32textnoindent"
    elif cur == "BodyText":
        new_style = "MDPI31text"
    if new_style and new_style != cur:
        edits.append((m.start(), m.end(), set_style(para, new_style)))
        report[new_style] = report.get(new_style, 0) + 1

for a, b, rep in reversed(edits):
    body = body[:a] + rep + body[b:]

# 3b. front matter the template prescribes but markdown cannot express:
# the article-type line above the title, the rule under the keywords, and the
# bold Abstract label. The editorial block (Academic Editor, Received, Revised,
# Accepted, Published, Citation, Copyright) is left out on purpose: the template
# marks it "to be added by editorial staff during production".
P = lambda st, runs="": ('<w:p><w:pPr><w:pStyle w:val="%s" /></w:pPr>%s</w:p>' % (st, runs))
paras2 = list(re.finditer(r"<w:p\b[^>]*>(?:(?!</w:p>).)*?</w:p>", body, re.S))
ins = []
for i, m in enumerate(paras2):
    st, txt = style_of(m.group(0)), text_of(m.group(0))
    if st == "MDPI17abstract" and txt == "Abstract":
        bolded = re.sub(r"<w:r>(?!<w:rPr>)", "<w:r><w:rPr><w:b /></w:rPr>", m.group(0))
        bolded = re.sub(r"<w:rPr>(?!<w:b )", "<w:rPr><w:b />", bolded)
        ins.append((m.start(), m.end(), bolded))
    elif st == "MDPI12title":
        run = '<w:r><w:t>Article</w:t></w:r>'
        ins.append((m.start(), m.start(), P("MDPI11articletype", run)))
    elif st == "MDPI18keywords":
        ins.append((m.end(), m.end(), P("MDPI19line")))
for a2, b2, rep in reversed(ins):
    body = body[:a2] + rep + body[b2:]
print("   front matter: article type, keyword rule and bold Abstract label added")
xml = xml[:body_m.start(1)] + body + xml[body_m.end(1):]

# 4b. schema order inside rPr and pPr.
# ECMA-376 fixes the order of these children, and Word enforces it where
# LibreOffice does not. pandoc emits bCs before b, and the styles it merges in
# emit color before b, which is invalid. Sorting is lossless: the children are
# the same, only their order changes.
RPR_ORDER = ["rStyle","rFonts","b","bCs","i","iCs","caps","smallCaps","strike","dstrike",
"outline","shadow","emboss","imprint","noProof","snapToGrid","vanish","webHidden","color",
"spacing","w","kern","position","sz","szCs","highlight","u","effect","bdr","shd","fitText",
"vertAlign","rtl","cs","em","lang","eastAsianLayout","specVanish","oMath"]
PPR_ORDER = ["pStyle","keepNext","keepLines","pageBreakBefore","framePr","widowControl","numPr",
"suppressLineNumbers","pBdr","shd","tabs","suppressAutoHyphens","kinsoku","wordWrap",
"overflowPunct","topLinePunct","autoSpaceDE","autoSpaceDN","bidi","adjustRightInd","snapToGrid",
"spacing","ind","contextualSpacing","mirrorIndents","suppressOverlap","jc","textDirection",
"textAlignment","textboxTightWrap","outlineLvl","divId","cnfStyle","rPr","sectPr","pPrChange"]

def sort_children(xml, tag, order):
    """Reorder the children of every <w:tag> into the schema sequence."""
    fixed = [0]
    def one(m):
        inner = m.group(1)
        # split into top-level child elements, self-closing or paired
        parts = re.findall(r"<w:([a-zA-Z]+)(?:\s[^>]*?)?/>|<w:([a-zA-Z]+)(?:\s[^>]*?)?>.*?</w:\2>",
                           inner, re.S)
        toks = re.findall(r"<w:[a-zA-Z]+(?:\s[^>]*?)?/>|<w:([a-zA-Z]+)(?:\s[^>]*?)?>.*?</w:\1>",
                          inner, re.S)
        elems = re.findall(r"(<w:([a-zA-Z]+)(?:\s[^>]*?)?/>|<w:([a-zA-Z]+)(?:\s[^>]*?)?>.*?</w:\3>)",
                           inner, re.S)
        if not elems:
            return m.group(0)
        items = [(e[0], e[1] or e[2]) for e in elems]
        if "".join(t for t, _ in items) != inner:
            return m.group(0)              # anything unexpected: leave untouched
        key = lambda it: order.index(it[1]) if it[1] in order else len(order)
        ordered = sorted(items, key=key)
        if ordered == items:
            return m.group(0)
        fixed[0] += 1
        return "<w:%s>%s</w:%s>" % (tag, "".join(t for t, _ in ordered), tag)
    out = re.sub(r"<w:%s>(.*?)</w:%s>" % (tag, tag), one, xml, flags=re.S)
    return out, fixed[0]

xml, n1 = sort_children(xml, "rPr", RPR_ORDER)
xml, n2 = sort_children(xml, "pPr", PPR_ORDER)
print(f"   schema order: {n1} rPr and {n2} pPr reordered in document.xml")

# 5. pStyle must be the FIRST child of pPr
def pstyle_first(m):
    inner = m.group(1)
    ps = re.search(r'<w:pStyle[^>]*/>', inner)
    if not ps or inner.lstrip().startswith("<w:pStyle"): return m.group(0)
    return "<w:pPr>" + ps.group(0) + inner.replace(ps.group(0), "", 1) + "</w:pPr>"
xml, nmoved = re.subn(r"<w:pPr>(.*?)</w:pPr>", pstyle_first, xml, flags=re.S)

# 6. jc must precede tblLook inside tblPr
def jc_order(m):
    inner = m.group(1)
    jc = re.search(r'<w:jc[^>]*/>', inner); lk = re.search(r'<w:tblLook[^>]*/>', inner)
    if not (jc and lk) or jc.start() < lk.start(): return m.group(0)
    inner = inner.replace(jc.group(0), "", 1)
    inner = inner.replace(lk.group(0), jc.group(0) + lk.group(0), 1)
    return "<w:tblPr>" + inner + "</w:tblPr>"
xml, njc = re.subn(r"<w:tblPr>(.*?)</w:tblPr>", jc_order, xml, flags=re.S)
open(doc, "w", encoding="utf-8").write(xml)

# 7. nsid must be exactly 8 hex digits
num = os.path.join(WORK, "word", "numbering.xml")
nnsid = 0
if os.path.exists(num):
    nx = open(num, encoding="utf-8").read()
    def fix_nsid(m):
        global nnsid
        v = m.group(1)
        if re.fullmatch(r"[0-9A-Fa-f]{8}", v): return m.group(0)
        nnsid += 1
        return f'<w:nsid w:val="{v.upper().zfill(8)[-8:]}"'
    nx = re.sub(r'<w:nsid w:val="([^"]*)"', fix_nsid, nx)
    open(num, "w", encoding="utf-8").write(nx)

# 8. PNG content type must be declared
ct = os.path.join(WORK, "[Content_Types].xml")
cx = open(ct, encoding="utf-8").read()
if 'Extension="png"' not in cx:
    cx = cx.replace("</Types>", '<Default Extension="png" ContentType="image/png"/></Types>')
    open(ct, "w", encoding="utf-8").write(cx)

# 9. the journal's own settings.xml
with zipfile.ZipFile(TMPL) as z:
    if "word/settings.xml" in z.namelist():
        open(os.path.join(WORK, "word", "settings.xml"), "wb").write(z.read("word/settings.xml"))

# 9z. endnotes. Step 9 copies the journal's settings.xml, which declares
# <w:endnotePr> with the separator endnotes -1 and 0. pandoc produces no
# endnotes.xml, so the package told Word to resolve separators that were not
# there, and Word reports the file as having unreadable content. LibreOffice
# ignores the dangling declaration and renders the document anyway, which is why
# every earlier check passed. Add the part, its content type and its relationship.
end_dst = os.path.join(WORK, "word", "endnotes.xml")
if "<w:endnotePr>" in open(os.path.join(WORK, "word", "settings.xml"), encoding="utf-8").read() \
        and not os.path.exists(end_dst):
    with zipfile.ZipFile(TMPL) as tz:
        open(end_dst, "wb").write(tz.read("word/endnotes.xml"))
    ctp = os.path.join(WORK, "[Content_Types].xml")
    ct = open(ctp, encoding="utf-8").read()
    if "endnotes.xml" not in ct:
        ct = ct.replace("</Types>",
            '<Override PartName="/word/endnotes.xml" ContentType="application/vnd.'
            'openxmlformats-officedocument.wordprocessingml.endnotes+xml"/></Types>', 1)
        open(ctp, "w", encoding="utf-8").write(ct)
    rp = os.path.join(WORK, "word", "_rels", "document.xml.rels")
    rl = open(rp, encoding="utf-8").read()
    if "endnotes.xml" not in rl:
        nxt = max(int(n) for n in re.findall(r'Id="rId(\d+)"', rl)) + 1
        rl = rl.replace("</Relationships>",
            '<Relationship Id="rId%d" Type="http://schemas.openxmlformats.org/'
            'officeDocument/2006/relationships/endnotes" Target="endnotes.xml"/>'
            "</Relationships>" % nxt, 1)
        open(rp, "w", encoding="utf-8").write(rl)
    print("   endnotes.xml added, with its content type and relationship")

# 9a. table styles. pandoc writes <w:tblStyle w:val="Table"/> but carries none of
# the reference document's table styles across, so the built file referenced a style
# it did not define. Word refuses a document with a dangling style reference;
# LibreOffice renders it anyway. Copy the journal's table styles in and point the
# tables at MDPI_4.1_three_line_table, which is the style IJMS prescribes.
tmpl_styles = zipfile.ZipFile(TMPL).read("word/styles.xml").decode("utf-8")
out_styles_p = os.path.join(WORK, "word", "styles.xml")
out_styles = open(out_styles_p, encoding="utf-8").read()
have = set(re.findall(r'<w:style [^>]*w:styleId="([^"]+)"', out_styles))
add = []
for sid in ("TableNormal", "TableGrid", "MDPItable", "MDPI41threelinetable"):
    if sid in have:
        continue
    m = re.search(r'<w:style [^>]*w:styleId="%s".*?</w:style>' % re.escape(sid), tmpl_styles, re.S)
    if m:
        add.append(m.group(0))
if add:
    out_styles = out_styles.replace("</w:styles>", "".join(add) + "</w:styles>", 1)
    open(out_styles_p, "w", encoding="utf-8").write(out_styles)
    print("   table styles added from the template: %d" % len(add))

n_tbl = xml.count('<w:tblStyle w:val="Table"')
xml = xml.replace('<w:tblStyle w:val="Table"', '<w:tblStyle w:val="MDPI41threelinetable"')
if n_tbl:
    # document.xml was written at step 6, so this change has to be written again
    open(doc, "w", encoding="utf-8").write(xml)
    print("   tblStyle Table -> MDPI41threelinetable: %d" % n_tbl)

# the same schema-order rule applies to style, tblPr, tcPr, trPr and lvl
MORE_ORDERS = {
 "style": ["name","aliases","basedOn","next","link","autoRedefine","hidden","uiPriority",
   "semiHidden","unhideWhenUsed","qFormat","locked","personal","personalCompose",
   "personalReply","rsid","pPr","rPr","tblPr","trPr","tcPr","tblStylePr"],
 "tblPr": ["tblStyle","tblpPr","tblOverlap","bidiVisual","tblStyleRowBandSize",
   "tblStyleColBandSize","tblW","jc","tblCellSpacing","tblInd","tblBorders","shd",
   "tblLayout","tblCellMar","tblLook","tblCaption","tblDescription"],
 "tcPr": ["cnfStyle","tcW","gridSpan","hMerge","vMerge","tcBorders","shd","noWrap",
   "tcMar","textDirection","tcFitText","vAlign","hideMark"],
 "trPr": ["cnfStyle","divId","gridBefore","gridAfter","wBefore","wAfter","cantSplit",
   "trHeight","tblHeader","tblCellSpacing","jc","hidden"],
 "lvl": ["start","numFmt","lvlRestart","pStyle","isLgl","suff","lvlText","lvlPicBulletId",
   "legacy","lvlJc","pPr","rPr"],
}

# 9b. apply the same schema ordering to every other part.
# styles.xml carries the styles pandoc merges into the template, and those put
# color before b. Word rejects the sequence; LibreOffice renders it anyway.
for part in ("styles.xml", "numbering.xml", "settings.xml", "fontTable.xml",
             "header1.xml", "header2.xml", "header3.xml",
             "footer1.xml", "footer2.xml", "footer3.xml"):
    fp = os.path.join(WORK, "word", part)
    if not os.path.exists(fp):
        continue
    t = open(fp, encoding="utf-8").read()
    t, a = sort_children(t, "rPr", RPR_ORDER)
    t, b = sort_children(t, "pPr", PPR_ORDER)
    for tg, od in MORE_ORDERS.items():
        t, c = sort_children(t, tg, od)
        b += c
    if a or b:
        open(fp, "w", encoding="utf-8").write(t)
        print(f"   schema order: {a} rPr and {b} pPr reordered in {part}")

# 10. repack with no directory entries (Word has refused those)
if os.path.exists(OUT): os.remove(OUT)
zf = zipfile.ZipFile(OUT, "w", zipfile.ZIP_DEFLATED)
for root, _, files in os.walk(WORK):
    for f in files:
        full = os.path.join(root, f)
        zf.write(full, os.path.relpath(full, WORK))
zf.close()

print("built", OUT)
for k, v in report.items(): print(f"   {k}: {v}")
print(f"   pPr reordered: {nmoved - 0 if False else nmoved}  (regex applied)")
print(f"   tblPr jc moved: {njc} (regex applied)")
print(f"   nsid padded: {nnsid}")
