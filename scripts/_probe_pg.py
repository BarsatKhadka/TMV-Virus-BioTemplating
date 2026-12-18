import urllib.request, urllib.error
UA={"User-Agent":"asmctx/0.1"}
urls=[
 "https://marks.hms.harvard.edu/proteingym/DMS_ProteinGym_substitutions.zip",
 "https://huggingface.co/datasets/OATML-Markslab/ProteinGym/resolve/main/DMS_ProteinGym_substitutions.zip",
]
for u in urls:
    try:
        r=urllib.request.Request(u,headers=UA,method="HEAD")
        with urllib.request.urlopen(r,timeout=30) as resp:
            cl=resp.headers.get("Content-Length")
            gb=int(cl)/1e9 if cl else None
            print(f"OK   {resp.status}  {gb:.2f} GB" if gb else f"OK {resp.status} size? ", u)
    except urllib.error.HTTPError as e:
        print(f"HTTP {e.code}", u)
    except Exception as e:
        print(f"ERR  {type(e).__name__}", u)
