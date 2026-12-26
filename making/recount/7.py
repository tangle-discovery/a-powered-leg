"""python making/recount/7.py [FOLDER]     how long one charge lasts walking, recounted
Route: joules a stride from measured strides and the maker's motor constants (walk.py); beside it what two built powered legs were measured to take at their batteries. Charge from the cell's nominal 2.6 Ah at 3.6 V."""
import sys; from walk import *
CELLS=10; WH=CELLS*2.6*3.6; USE=(.80,.89,.95)      # share of the nominal charge that comes out at 2 to 4 A before the first cell is empty; assumed
SEEN=dict(Utah=dict(J_per_kg_stride=.27,ms=1.25,electronics_W=2,what="Utah leg, knee, ankle and toe, measured at the battery",link="https://pmc.ncbi.nlm.nih.gov/articles/PMC9894662/"),
 Michigan=dict(J_stride={"0.9":20.7,"1.1":14.4,"1.3":10.2,"1.6":46.2},electronics_W=20,what="Michigan leg, same maker's larger motors, one wearer, net of what came back",link="https://locolab.robotics.umich.edu/documents/EleryGregg-TRO20preprint.pdf"))
if __name__=="__main__":
    lo=dict(PAR,eta=.93,drag=.01,fe=4.,electronics=2.,fans=2.,brake=1.,Tw=80.); hi=dict(PAR,eta=.86,drag=.04,fe=15.,electronics=5.,fans=4.1,brake=5.,Tw=120.); o={}
    for kg in(80,100):
        m,_=need("level",kg); a,_=need("level",kg,lo); b,_=need("level",kg,hi); T=m["T"]; E=[WH*3600*u for u in USE]; h=lambda e,j:e/j*T/3600; mech=(m["k_mech"]+m["a_mech"])*T
        o[str(kg)]=dict(joules_a_stride=dict(theirs=round(m["J"]),low=round(a["J"]*.8),high=round(b["J"])),hours=dict(theirs=round(h(E[1],m["J"]),2),low=round(h(E[0],b["J"]),2),high=round(h(E[2],a["J"]*.8),2)),steps_both_feet=round(2*E[1]/m["J"],-2),stride_s=round(T,2),speed_ms=round(m["v"],2),
          where_it_goes_J={"copper of the ankle's motor":round(m["a_cu"]*T,1),"copper of the knee's motor":round(m["k_cu"]*T,1),"iron of both":round((m["k_fe"]+m["a_fe"])*T,1),"friction":round((m["k_friction"]+m["a_friction"])*T,1),"drive boards":round((m["k_inv"]+m["a_inv"])*T,1),"fans, computer, brake":round(m["base"]*T,1),"into the ground and the body (net)":round(mech,1)},
          a_leg_like_Utahs_would_take_J=round(.27*kg+(m["base"]-2)*T))
    save(7,dict(name="How long one charge lasts walking",unit="J a stride; hours",charge_Wh=WH,**o,seen_on_built_legs=SEEN,would_worry_me_percent=25,note="low takes 20 % off for a wearer whose push is weaker than an able man's"))
