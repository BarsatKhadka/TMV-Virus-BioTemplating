import pathlib
p = pathlib.Path("scripts/decoy_control.py")
s = p.read_text(encoding="utf-8")
s = s.replace('DECOY_SEEDS = (11, 22, 33)',
              'DECOY_SEEDS = (11, 22, 33)\nMATCHED = False  # set by --matched')
s = s.replace('''    ap.add_argument("--limit", type=int, default=None)
    args = ap.parse_args()''',
'''    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--matched", action="store_true",
                    help="distance-matched decoy: removes the clash confound")
    args = ap.parse_args()
    global MATCHED, OUT
    MATCHED = args.matched
    if MATCHED:
        OUT = OUT.with_name("decoy_control_matched.json")
    print(f"decoy mode: {'DISTANCE-MATCHED' if MATCHED else 'plain rotation'}")''')
s = s.replace('        "min_dist_native": min_heavy_distance(ctx),',
              '        "min_dist_native": native_dist,')
p.write_text(s, encoding="utf-8")
print("patched")
