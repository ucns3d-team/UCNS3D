#!/usr/bin/env python3
"""
Build the LaTeX guide docs/UCNS3D_tutorials.tex (and the PDF, if pdflatex is available) from the
top-level README.md and the README.md of every tutorial.

    python3 docs/build_tex.py            # writes the .tex and compiles it twice
    python3 docs/build_tex.py --no-pdf   # .tex only (e.g. to upload to Overleaf with the figures)

Figures: where figures/NAME.pdf exists next to figures/NAME.png the vector PDF is used
(line plots, mesh pictures) unless it is larger than --max-vector-kb; contour plots exist only
as PNG. Raster figures are down-sampled into docs/_img (needs Pillow) so the guide stays small.
Only the Markdown subset used by the tutorial pages is supported: headings, paragraphs, bold,
inline code, links, images, pipe tables, fenced code blocks, bullet and numbered lists.
"""
import argparse, glob, os, re, shutil, subprocess

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOCS = os.path.join(ROOT, "docs")
ap = argparse.ArgumentParser()
ap.add_argument("--no-pdf", action="store_true"); ap.add_argument("--pdflatex", default=None)
ap.add_argument("--max-px", type=int, default=1300, help="largest width of a mesh or line picture stored as raster in the guide")
ap.add_argument("--max-px-contour", type=int, default=2400, help="largest width of a contour plot in the guide")
ap.add_argument("--quality", type=int, default=92, help="JPEG quality of the contour plots in the guide")
ap.add_argument("--max-vector-kb", type=int, default=300, help="vector figures above this size are replaced by their PNG")
A = ap.parse_args()

UNI = {"ρ": r"\rho", "γ": r"\gamma", "α": r"\alpha", "β": r"\beta", "δ": r"\delta", "Δ": r"\Delta", "θ": r"\theta",
       "η": r"\eta", "λ": r"\lambda", "μ": r"\mu", "ν": r"\nu", "π": r"\pi", "σ": r"\sigma", "τ": r"\tau", "ω": r"\omega",
       "Ω": r"\Omega", "φ": r"\varphi", "ε": r"\varepsilon", "κ": r"\kappa", "ξ": r"\xi", "ζ": r"\zeta", "∂": r"\partial",
       "∇": r"\nabla", "≤": r"\le", "≥": r"\ge", "≈": r"\approx", "≠": r"\ne", "×": r"\times", "·": r"\cdot", "±": r"\pm",
       "∞": r"\infty", "√": r"\surd", "→": r"\rightarrow", "←": r"\leftarrow", "∓": r"\mp", "∼": r"\sim", "≪": r"\ll",
       "≫": r"\gg", "∈": r"\in", "∑": r"\sum", "∫": r"\int", "°": r"^{\circ}", "²": r"^{2}", "³": r"^{3}", "¹": r"^{1}",
       "⁴": r"^{4}", "⁵": r"^{5}", "⁶": r"^{6}", "⁷": r"^{7}", "⁸": r"^{8}", "⁹": r"^{9}", "⁰": r"^{0}", "⁻": r"^{-}", "⁺": r"^{+}",
       "₀": r"_{0}", "₁": r"_{1}", "₂": r"_{2}", "₃": r"_{3}", "₄": r"_{4}", "∞": r"\infty", "∝": r"\propto", "′": r"'",
       "½": r"\tfrac{1}{2}", "⟨": r"\langle", "⟩": r"\rangle", "‖": r"\|", "∥": r"\|", "−": "-", "∗": r"\ast", "≡": r"\equiv",
       "ℓ": r"\ell", "\ue000": r"\tilde{\nu}", "Γ": r"\Gamma", "Σ": r"\Sigma", "Φ": r"\Phi", "ψ": r"\psi", "χ": r"\chi", "∆": r"\Delta", "µ": r"\mu"}
TXT = {"—": "---", "–": "--", "…": r"\ldots{}", "“": "``", "”": "''", "‘": "`", "’": "'", "\u00a0": "~", "✓": r"\checkmark{}",
       "é": r"\'e", "è": r"\`e", "ö": r'\"o', "ü": r'\"u', "ä": r'\"a', "ç": r"\c{c}", "É": r"\'E", "ô": r"\^o", "í": r"\'i", "á": r"\'a"}
SPECIAL = {"\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "$": r"\$", "#": r"\#", "_": r"\_", "{": r"\{", "}": r"\}",
           "~": r"\textasciitilde{}", "^": r"\textasciicircum{}", "<": r"\textless{}", ">": r"\textgreater{}", "|": r"\textbar{}"}


def esc(s):
    """escape plain text for LaTeX (no markdown handling)"""
    sup = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺", "0123456789-+"); sub = str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789")
    s = re.sub("[⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺]+", lambda m: "\x01" + m.group(0).translate(sup) + "\x02", s)
    s = re.sub("[₀₁₂₃₄₅₆₇₈₉]+", lambda m: "\x03" + m.group(0).translate(sub) + "\x02", s)
    out = []
    for ch in s.replace("ν\u0303", "\ue000"):
        if ch in SPECIAL: out.append(SPECIAL[ch])
        elif ch in UNI: out.append("\x04" + UNI[ch] + "\x05")
        elif ch in TXT: out.append(TXT[ch])
        elif ord(ch) > 127: out.append("?")
        else: out.append(ch)
    s = "".join(out)
    s = s.replace("\x01", "\x04^{").replace("\x03", "\x04_{").replace("\x02", "}\x05")
    s = s.replace("\x05\x04", " ")
    return s.replace("\x04", "\\ensuremath{").replace("\x05", "}")                       # merge adjacent maths: x^{2}_{1}


def code_esc(s):
    out = []
    for ch in s.replace("ν\u0303", "\ue000"):
        if ch in SPECIAL: out.append(SPECIAL[ch])
        elif ch in UNI: out.append(r"\ensuremath{" + UNI[ch] + "}")
        elif ch in TXT: out.append(TXT[ch] if ch not in "—–" else "-")
        elif ord(ch) > 127: out.append("?")
        else: out.append(ch)
    s = "".join(out).replace("--", "-{}-")
    return re.sub(r"([/_.=,:])(?=\S)", r"\1\\allowbreak{}", s)


def label_of(folder):
    return "chap:" + re.sub(r"[^A-Za-z0-9]", "", folder)


def inline(s, base):
    """markdown inline -> LaTeX"""
    tok = []
    def keep(x): tok.append(x); return f"\x00{len(tok)-1}\x00"
    s = re.sub(r"`([^`]+)`", lambda m: keep(r"\texttt{" + code_esc(m.group(1)) + "}"), s)
    def link(m):
        text, tgt = m.group(1), m.group(2)
        if tgt.startswith("http"):
            return keep(r"\href{" + tgt.replace("%", r"\%").replace("#", r"\#") + "}{" + inline(text, base) + "}")
        p = os.path.normpath(os.path.join(base, tgt.split("#")[0]))
        if os.path.basename(p) == "README.md":
            d = os.path.dirname(p)
            lab = label_of("top" if d == ROOT else os.path.basename(d))
            return keep(r"\hyperref[" + lab + "]{" + inline(text, base) + "}")
        rel = os.path.relpath(p, ROOT)
        if text.replace("`", "").strip().endswith(os.path.basename(tgt)) or text.strip() == tgt:
            return keep(r"\texttt{" + code_esc(rel) + "}")
        return keep(inline(text, base) + r" (\texttt{" + code_esc(rel) + "})")
    s = re.sub(r"(?<!!)\[([^\]]+)\]\(([^)\s]+)\)", link, s)
    s = esc(s)
    s = re.sub(r"\*\*(.+?)\*\*", r"\\textbf{\1}", s)
    s = re.sub(r"(?<![\\\w*])\*(?!\s)(.+?)(?<!\s)\*(?!\w)", r"\\emph{\1}", s)
    return re.sub("\x00(\\d+)\x00", lambda m: tok[int(m.group(1))], s)


def figure(alt, path, base):
    """vector PDF twin if it is small; otherwise the PNG, down-sampled into docs/_img to keep the guide small
    (mesh and line pictures stay PNG, contour plots become JPEG)"""
    p = os.path.normpath(os.path.join(base, path))
    pdf = os.path.splitext(p)[0] + ".pdf"
    if os.path.exists(pdf) and os.path.getsize(pdf) <= A.max_vector_kb * 1024:
        use = pdf
    elif os.path.exists(p):
        from PIL import Image
        os.makedirs(os.path.join(DOCS, "_img"), exist_ok=True)
        lineart = os.path.exists(pdf)
        stem = os.path.relpath(os.path.splitext(p)[0], ROOT).replace(os.sep, "_").replace("_figures_", "_")
        use = os.path.join(DOCS, "_img", stem + (".png" if lineart else ".jpg"))
        if not os.path.exists(use) or os.path.getmtime(use) < os.path.getmtime(p):
            im = Image.open(p).convert("RGBA")
            bg = Image.new("RGBA", im.size, "white"); bg.alpha_composite(im); im = bg.convert("RGB")
            mx = A.max_px if lineart else A.max_px_contour
            if im.width > mx:
                im = im.resize((mx, round(im.height * mx / im.width)), Image.LANCZOS)
            if lineart: im.quantize(64).save(use, optimize=True)
            else: im.save(use, quality=A.quality, subsampling=0, optimize=True)  # full colour resolution
    else:
        return r"\par\textbf{[missing figure: " + esc(os.path.relpath(p, ROOT)) + r"]}\par"
    rel = os.path.relpath(use, DOCS).replace(os.sep, "/")
    hmax = "0.62" if use.endswith(".jpg") else "0.42"  # contour plots may use more of the page
    return ("\\begin{center}\n\\includegraphics[width=\\linewidth,height=" + hmax + "\\textheight,keepaspectratio]{" + rel + "}\n\\end{center}")


def table(rows, base):
    cells = [[c.strip() for c in re.split(r"(?<!\\)\|", r.strip().strip("|"))] for r in rows]
    align = cells[1]; head = cells[0]; body = cells[2:]
    n = len(head)
    body = [(r + [""] * n)[:n] for r in body]
    plain = lambda c: re.sub(r"[`*]|\[([^\]]*)\]\([^)]*\)", r"\1", c)
    width = [max([len(plain(head[j]))] + [len(plain(r[j])) for r in body]) for j in range(n)]
    longest_word = [max([max((len(w) for w in plain(x).split()), default=0) for x in [head[j]] + [r[j] for r in body]]) for j in range(n)]
    w = [max(min(x, 60), 1.3 * lw, 3) + 2.5 for x, lw in zip(width, longest_word)]
    tot = sum(w)
    spec = []
    avail = 0.985 - 0.022 * n
    for j in range(n):
        frac = avail * w[j] / tot
        al = "\\raggedleft" if align[j].endswith(":") and not align[j].startswith(":") else "\\raggedright"
        spec.append(">{" + al + "\\arraybackslash\\hspace{0pt}}p{" + f"{frac:.3f}" + "\\linewidth}")
    out = ["\\begingroup" + ("\\footnotesize" if n >= 7 else "\\small") + "\\setlength{\\tabcolsep}{" + ("3pt" if n >= 7 else "5pt") + "}\\renewcommand{\\arraystretch}{1.15}", "\\begin{longtable}{@{}" + "".join(spec) + "@{}}", "\\toprule"]
    if any(h for h in head):
        out += [" & ".join("\\textbf{" + inline(h, base) + "}" for h in head) + " \\\\", "\\midrule", "\\endhead"]
    for r in body:
        out.append(" & ".join(inline(c, base) for c in r) + " \\\\")
    out += ["\\bottomrule", "\\end{longtable}", "\\endgroup"]
    return "\n".join(out)


def convert(md_path, folder, top=False):
    base = os.path.dirname(md_path)
    L = open(md_path, encoding="utf-8").read().split("\n")
    out, i, stack = [], 0, []                                       # stack of (indent, env)
    def close(to=-1):
        while stack and stack[-1][0] > to: out.append("\\end{" + stack.pop()[1] + "}")
    while i < len(L):
        l = L[i]
        if l.strip().startswith("```"):
            close(); j = i + 1; code = []
            while j < len(L) and not L[j].strip().startswith("```"): code.append(L[j]); j += 1
            txt = "\n".join(code)
            for k, v in list(TXT.items()) + [("−", "-"), ("×", "x"), ("≤", "<="), ("≥", ">="), ("→", "->")]:
                txt = txt.replace(k, v if len(v) == 1 or v in ("<=", ">=", "->", "x", "-") else {"---": "-", "--": "-"}.get(v, "?"))
            txt = "".join(c if ord(c) < 128 else "?" for c in txt)
            width = max((len(c.expandtabs(8)) for c in txt.split("\n")), default=0)
            size = "" if width <= 92 else "[fontsize=\\scriptsize]" if width <= 108 else "[fontsize=\\tiny]"
            out += ["\\begin{Verbatim}" + size, txt.expandtabs(8), "\\end{Verbatim}"]
            i = j + 1; continue
        m = re.match(r"^(#{1,4})\s+(.*)$", l)
        if m:
            close(); lev, title = len(m.group(1)), m.group(2).strip()
            if lev == 1:
                if top: out.append("\\chapter*{Introduction}\\addcontentsline{toc}{chapter}{Introduction}\\label{" + label_of("top") + "}\\markboth{Introduction}{Introduction}")
                else:
                    title = re.sub(r"^Tutorial\s+\d+\s*[—–:-]+\s*", "", title)
                    out.append("\\chapter{" + inline(title, base) + "}\\label{" + label_of(folder) + "}")
            else:
                title = re.sub(r"^\d+(\.\d+)*\.?\s+", "", title)
                cmd = {2: "section", 3: "subsection", 4: "subsubsection"}[lev] + ("*" if top else "")
                out.append("\\" + cmd + "{" + inline(title, base) + "}")
            i += 1; continue
        if l.lstrip().startswith("|") and i + 1 < len(L) and re.match(r"^\s*\|?[\s:|-]+\|?\s*$", L[i + 1]) and "-" in L[i + 1]:
            close(); j = i
            while j < len(L) and L[j].lstrip().startswith("|"): j += 1
            out.append(table(L[i:j], base)); i = j; continue
        m = re.match(r"^\s*!\[([^\]]*)\]\(([^)]+)\)\s*$", l)
        if m:
            out.append(figure(m.group(1), m.group(2), base)); i += 1; continue
        m = re.match(r"^(\s*)([-*+]|\d+[.)])\s+(.*)$", l)
        if m:
            ind = len(m.group(1)); env = "itemize" if m.group(2) in "-*+" else "enumerate"
            close(ind)
            if not stack or stack[-1][0] < ind:
                start = int(m.group(2)[:-1]) if env == "enumerate" else 1
                out.append("\\begin{" + env + "}" + (f"[start={start}]" if start > 1 else "")); stack.append((ind, env))
            elif stack[-1][1] != env:
                out.append("\\end{" + stack.pop()[1] + "}"); out.append("\\begin{" + env + "}"); stack.append((ind, env))
            item = m.group(3); j = i + 1
            while j < len(L) and L[j].strip() and not re.match(r"^\s*([-*+]|\d+[.)])\s+", L[j]) and not L[j].strip().startswith(("```", "|", "#", "![")):
                item += " " + L[j].strip(); j += 1
            out.append("\\item " + inline(item, base)); i = j; continue
        if not l.strip():
            # a blank line inside a list keeps the list open if the next non-blank line is indented or an item
            j = i + 1
            while j < len(L) and not L[j].strip(): j += 1
            if stack and j < len(L):
                nxt = L[j]; ind = len(nxt) - len(nxt.lstrip())
                if not (re.match(r"^\s*([-*+]|\d+[.)])\s+", nxt) or ind > stack[-1][0] or
                        (stack[-1][1] == "enumerate" and (nxt.strip().startswith("```") or re.match(r"^\s*!\[", nxt)))):
                    close()
            out.append(""); i += 1; continue
        para = [l.strip()]; j = i + 1
        while j < len(L) and L[j].strip() and not re.match(r"^\s*([-*+]|\d+[.)])\s+|^#{1,4}\s|^\s*```|^\s*\||^\s*!\[", L[j]):
            para.append(L[j].strip()); j += 1
        out.append(inline(" ".join(para), base)); i = j
    close()
    return "\n".join(out)


PRE = r"""\documentclass[11pt,a4paper,oneside]{report}
\usepackage[T1]{fontenc}
\usepackage[utf8]{inputenc}
\usepackage{lmodern}
\usepackage{microtype}
\usepackage[a4paper,margin=25mm]{geometry}
\usepackage{graphicx,xcolor,booktabs,longtable,array,amsmath,amssymb}
\usepackage{fancyvrb,enumitem,titlesec,fancyhdr,parskip}
\usepackage[hidelinks,colorlinks=true,linkcolor=blue!50!black,urlcolor=blue!50!black]{hyperref}
\renewcommand{\chaptername}{Tutorial}
\titleformat{\chapter}[display]{\normalfont\Large\bfseries}{\chaptertitlename\ \thechapter}{6pt}{\huge}
\titlespacing*{\chapter}{0pt}{-10pt}{18pt}
\setlist{itemsep=2pt,topsep=4pt}
\setlength{\LTpre}{6pt}\setlength{\LTpost}{6pt}
\definecolor{codebg}{gray}{0.95}
\fvset{fontsize=\footnotesize,frame=single,framesep=4pt,rulecolor=\color{black!25},xleftmargin=2pt,xrightmargin=2pt}
\pagestyle{fancy}\fancyhf{}\fancyhead[L]{\small\nouppercase{\leftmark}}\fancyhead[R]{\small UCNS3D tutorials}
\fancyfoot[C]{\thepage}\setlength{\headheight}{14pt}
\fancypagestyle{plain}{\fancyhf{}\fancyfoot[C]{\thepage}\renewcommand{\headrulewidth}{0pt}}
\renewcommand{\chaptermark}[1]{\markboth{\chaptername\ \thechapter: #1}{}}
\setcounter{secnumdepth}{2}\setcounter{tocdepth}{1}
\emergencystretch=2em
\begin{document}
\begin{titlepage}\centering\vspace*{45mm}
{\Huge\bfseries UCNS3D tutorials\par}\vspace{8mm}
{\Large Step-by-step cases in two and three dimensions\par}\vspace{3mm}
{\large Finite volume and Discontinuous Galerkin\par}\vfill
{\large Version @VERSION@\par}\vspace{2mm}
{\large @DATE@\par}\vspace{10mm}
{\small Distributed under the GNU General Public License, version 3\par}
\end{titlepage}
\tableofcontents
"""

import datetime
_v = open(os.path.join(ROOT, "VERSION")).read().split()   # version number, ISO date
_d = datetime.date.fromisoformat(_v[1])
PRE = PRE.replace("@VERSION@", _v[0]).replace("@DATE@", f"{_d.day} {_d.strftime('%B %Y')}")
parts = [PRE, convert(os.path.join(ROOT, "README.md"), "top", top=True)]
n = 0
for d in sorted(glob.glob(os.path.join(ROOT, "T[0-9][0-9]_*"))):
    f = os.path.join(d, "README.md")
    if os.path.exists(f):
        parts.append("\n% " + "=" * 70 + "\n% " + os.path.basename(d) + "\n" + convert(f, os.path.basename(d))); n += 1
parts.append("\\end{document}\n")
tex = os.path.join(DOCS, "UCNS3D_tutorials.tex")
open(tex, "w", encoding="utf-8").write("\n".join(parts))
print(f"wrote {tex} ({n} tutorials)")

if not A.no_pdf:
    exe = A.pdflatex or shutil.which("pdflatex") or (glob.glob(os.path.expanduser("~/.TinyTeX/bin/*/pdflatex")) or [None])[0]
    if not exe:
        print("pdflatex not found: compile docs/UCNS3D_tutorials.tex yourself (or pass --pdflatex PATH)")
    else:
        for k in range(3):
            r = subprocess.run([exe, "-interaction=nonstopmode", "-halt-on-error", "UCNS3D_tutorials.tex"], cwd=DOCS,
                               capture_output=True, text=True, errors="replace")
            if r.returncode:
                o = r.stdout.split("\n"); k = next((i for i, x in enumerate(o) if x.startswith("!")), len(o) - 12)
                print("\n".join(o[k:k + 12])); raise SystemExit("pdflatex failed")
        over = len(re.findall(r"Overfull \\hbox", open(os.path.join(DOCS, "UCNS3D_tutorials.log"), errors="replace").read()))
        for e in ("aux", "log", "out", "toc"):
            p = os.path.join(DOCS, "UCNS3D_tutorials." + e)
            if os.path.exists(p): os.remove(p)
        pdf = os.path.join(DOCS, "UCNS3D_tutorials.pdf")
        print(f"wrote {pdf} ({os.path.getsize(pdf)/1e6:.2f} MB), overfull boxes: {over}")
