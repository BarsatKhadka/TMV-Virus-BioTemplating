import time, sys, warnings
warnings.filterwarnings("ignore")
sys.path.insert(0,"src")
from asmctx.scoring import ProteinMPNNScorer
from asmctx.structure import fetch, load_assembly, neighbourhood, rank_neighbours

s = ProteinMPNNScorer("/root/ProteinMPNN","v_48_020",mode="unconditional",device="cpu")
asm = load_assembly(fetch("6sae","data/structures",fmt="cif"))
best = max(asm.chain_ids[:20], key=lambda c: sum(1 for _,_,n in rank_neighbours(asm,c) if n>0))
for k in (1,2):
    ctx = neighbourhood(asm,best,k)
    t0=time.time(); s.log_probs(ctx); t_u=time.time()-t0
    t0=time.time(); s.conditional_log_probs(ctx,n_orders=1); t_c=time.time()-t0
    print(f"k={k} chains={ctx.n_chains} L_tgt={len(ctx.target)} L_tot={ctx.n_residues}")
    print(f"   uncond {t_u:6.2f}s   conditional(1 order) {t_c:7.2f}s")
