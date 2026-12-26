"""python check/block.py runs/X.pol : the block and the answer to it, beside King 2019 and Eveld 2022 (same rig: 16 kg of steel, 7.5 cm high, 12.5 cm long, 1.25 cm of firm foam in front, riding on the belt; 1.1 m/s). 1500 practice trips, two sound legs."""
import sys,ctypes,os,subprocess,numpy as np
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); subprocess.run("g++ -std=c++20 -O3 -march=native -ffp-contract=off -fno-math-errno -w -shared -fPIC train/search.cpp -o build/search.so -pthread",shell=True,check=True)
L=ctypes.CDLL(os.path.abspath("build/search.so")); D=ctypes.POINTER(ctypes.c_double); ptr=lambda a:a.ctypes.data_as(D); N=1500; o=np.zeros((N,10)); n=L.strategies(sys.argv[1].encode(),N,ctypes.c_double(.15),ctypes.c_double(.79),6161,ptr(o)); o=o[:n]
at,kind,ok,peak,imp,ms,dv,mass,high=o.T[:9]
print("share that lifts the foot over      ours            people (Eveld 2022, seven sound adults)   ours that survive: lifted over / put down")
for a,b,l,t in ((.15,.40,86,86),(.40,.60,40,64),(.60,.80,0,38)):
    s=(at>=a)&(at<b); g=lambda k:f"{ok[s&k].mean():.0%} of {(s&k).sum()}" if (s&k).any() else "-"; print(f"  caught at {a:.2f} to {b:.2f} of swing   {(kind[s]==0).mean():4.0%} of {s.sum():4d}     {l/t:4.0%} of {t}{'':27s}{g(kind==0)} / {g(kind>0)}")
w=np.array([(at<.4).sum(),((at>=.4)&(at<.6)).sum(),(at>=.6).sum()]); print(f"survived {ok.mean():.1%} (people 189 of 190 and 214 of 214)")
q=lambda x:" / ".join(f"{v:.3g}" for v in np.percentile(x,[10,50,90])); print("block, 10th / middle / 90th of 100 trips: highest push N",q(peak),"; push times time in the first 100 ms, Ns",q(imp),"; ms of push in the first 300",q(ms),"; body slowed after 100 ms, m/s",q(dv)); print("height cm",q(100*high),f"; higher than the real 7.5 cm in {(high>.0751).mean():.0%} of trips")
