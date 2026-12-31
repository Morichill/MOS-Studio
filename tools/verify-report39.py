"""Audit the local source links and the standalone and combined MOS report."""
from pathlib import Path
import re
from pypdf import PdfReader

ROOT = Path(__file__).resolve().parents[1]
OFFSET = 334


def check(condition, message):
    if not condition:
        raise ValueError(message)


def verify_links():
    count = 0
    for name in ("README.md", "data/README.md", "CONTRIBUTING.md", "docs/EMC-2.19.md", "docs/Release-2.19.md"):
        source = ROOT / name
        for link in re.findall(r"\]\(([^)]+)\)", source.read_text(encoding="utf-8")):
            if ":" in link or link.startswith("#"):
                continue
            target = (source.parent / link.partition("#")[0]).resolve()
            check(target.is_relative_to(ROOT) and target.exists(), f"{name}: {link}")
            count += 1
    print(f"Checked {count} local Markdown links")


def jump(book, page, bottom, destination, x=60, end=540):
    links = [a.get_object() for a in book.pages[page]["/Annots"]]
    area = [x, bottom, end, bottom + 26]
    targets = [a["/Dest"][0].idnum for a in links if list(a.get("/Rect", [])) == area]
    check(targets == [book.pages[destination].indirect_reference.idnum], f"Link on p. {page + 1}")


def citations(page):
    return [item["/A"]["/URI"] for item in (a.get_object() for a in page.get("/Annots", []))
            if item.get("/A") and "/URI" in item["/A"]]


def verify_pdf():
    study = PdfReader(ROOT / "docs" / "EMC-2.19.pdf")
    book = PdfReader(ROOT / "docs" / "Physics.pdf")
    try:
        count = len(study.pages)
        check(count >= 36 and len(study.outline) == count, "Missing section or bookmark")
        check(len(book.pages) == OFFSET + count, "Missing chapters or repeated appendix")
        check(book.metadata.get("/MOSLinks") == "2.19", "Stale PDF metadata")
        jump(book, 0, 53, 217)
        jump(book, 0, 806, 287, end=434)
        jump(book, 0, 806, OFFSET, x=434)
        jump(book, 130, 131, 138)
        cover = book.pages[0].extract_text()
        check(f"335–{OFFSET + count}" in cover, "Stale page range on cover")
        for i, page in enumerate(study.pages):
            local = page.extract_text()
            check(len(local) > 340 and "\ufffd" not in local, f"Text on p. {i+1}")
            check(local == book.pages[OFFSET+i].extract_text(), f"Different content on p. {i+1}")
            check(study.get_destination_page_number(study.outline[i]) == i, f"Bookmark {i+1}")
        refs = citations(study.pages[-1])
        check(len(refs) >= 5 and refs == citations(book.pages[-1]), "Incomplete source links")
        print(f"Checked {count} pages, {len(refs)} references, cover and cross-references")
    finally:
        study.close()
        book.close()


def verify_handout():
    brief = PdfReader(ROOT / "docs" / "Brief-2.19.pdf")
    try:
        check(len(brief.pages) == len(brief.outline) == 3, "Incomplete handout")
        for i, page in enumerate(brief.pages):
            check(brief.get_destination_page_number(brief.outline[i]) == i, f"Handout bookmark {i+1}")
            check(len(page.extract_text()) > 580, f"Handout text {i+1}")
        check([len(citations(p)) for p in brief.pages] == [1, 0, 2], "Handout references")
        print("Checked the three-page handout")
    finally:
        brief.close()



if __name__ == "__main__":
    verify_links()
    verify_pdf()
    verify_handout()
