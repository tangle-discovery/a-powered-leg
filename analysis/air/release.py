"""The figures the heat sums take from one solved field of the second code:  FREE=0 python release.py <field.npz> <heat line of foamleg.py read, a file> <grids> <case> <cell mm>
share, weaker_side: air down behind the guards at the top, z 400 (lower down room air joins through the gaps and would be counted as the fans'). enter: warmth of the plate it brings in at the top, z 400. s: the plate's warmth in the air that touches the ankle motor, mean over its wall (that wall gives no heat in this share, so this is the air it feels)."""
import sys,os,json,numpy as np; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
def main(f,line,W,case,h):
    import foamleg as fl; k,zone,lo,R,duct=fl.world(W,case,float(h)); o=np.load(f); J=json.load(open(line)); T=np.full(int(np.prod(k.shape)),np.nan,np.float32); T[o["idx"]]=o["T"][0]; T=T.reshape(k.shape); v=[]
    assert tuple(o["shape"])==k.shape
    for a in range(3):
        v.append(T[R[a][0]==6]); hi=[slice(None)]*3; lw=[slice(None)]*3; hi[a],lw[a]=slice(1,None),slice(0,-1); v.append(T[tuple(hi)][R[a][1][tuple(lw)]==6])
    v=np.concatenate(v); v=v[np.isfinite(v)]; c=duct.close(f,W); g=duct.guards(f); L,Q=g["left_z400"]["l_s"],g["right_z400"]["l_s"]; tot=J["l_s"]["sum"]; e=[g[q+"_z400"] for q in("left","right")]; en=sum(x["l_s"]*x["warmth"][0] for x in e)/sum(x["l_s"] for x in e)
    print(json.dumps(dict(cell_mm=float(h),closes=c["closes"],off_percent=c["off_percent"],at_l_s=tot,share=round((L+Q)/tot,3),enter=round(en,3),G=J["heat_W_K"]["ankle"],s=round(float(v.mean()),3),weaker_side=round(Q/(L+Q),3),plate_W_K_at_this_flow=J["heat_W_K"]["plate"],knee_part_W_K=J["heat_W_K"].get("knee"),settled=J["settled"],out_of_range_percent=J["cells_out_of_range_percent"],heat_closes={k:[v["off_percent"],v["change_in_the_last_round_percent"]] for k,v in J["heat_closes"].items() if k in("plate","ankle")})))
if __name__=="__main__": main(*sys.argv[1:6])
