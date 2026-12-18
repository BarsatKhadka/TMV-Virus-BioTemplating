import pathlib
p = pathlib.Path("scripts/figures.py"); s = p.read_text(encoding="utf-8")
s = s.replace("""    s6 = fig6(df)""", """    n7 = fig7(df)
    if n7:
        print(f"fig7 cross-model: {n7} shared assays")
    s6 = fig6(df)""")
p.write_text(s, encoding="utf-8"); print("ok")
