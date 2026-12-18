"""Print slide text from a .pptx without opening it in any application."""
import re
import sys
import zipfile

z = zipfile.ZipFile(sys.argv[1])
slides = sorted((n for n in z.namelist() if re.match(r"ppt/slides/slide\d+\.xml$", n)),
                key=lambda n: int(re.findall(r"\d+", n)[0]))
media = sum(1 for n in z.namelist() if n.startswith("ppt/media/"))
print(len(slides), "slides;", media, "media files")
for n in slides:
    x = z.read(n).decode("utf-8", "ignore")
    paras = re.findall(r"<a:p>.*?</a:p>", x, re.S)
    lines = ["".join(re.findall(r"<a:t>(.*?)</a:t>", p, re.S)).strip() for p in paras]
    lines = [t for t in lines if t]
    num = re.findall(r"\d+", n)[0]
    print("\n--- slide " + num + " ---")
    print("\n".join(lines))
