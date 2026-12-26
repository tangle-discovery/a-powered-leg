import xml.etree.ElementTree as E,json,sys
S,O=sys.argv[1:]
b=E.parse(S+"/hw/n1/moteus_n1.brd").getroot().find("drawing/board"); pop={}
for p in E.parse(S+"/hw/n1/moteus_n1.sch").getroot().iter("part"): pop[p.get("name")]={x.get("name"):x.get("value") for x in p.findall("attribute")}
pk={(l.get("name"),p.get("name")):p for l in b.find("libraries") for p in l.iter("package")}; el=[];P={}; no=[]
for e in b.find("elements"):
    a=dict(pop.get(e.get("name"),{})); a.update({x.get("name"):x.get("value") for x in e.findall("attribute") if x.get("value")}); p=pk[e.get("library"),e.get("package")]
    P[e.get("package")]=dict(smd=[[float(q.get("x")),float(q.get("y")),float(q.get("dx")),float(q.get("dy")),float((q.get("rot") or "R0").strip("SMR") or 0)] for q in p.findall("smd")],pad=[[float(q.get("x")),float(q.get("y")),float(q.get("diameter") or 0),float(q.get("drill"))] for q in p.findall("pad")])
    if a.get("POPULATE")!="1": no.append((e.get("name"),e.get("package"),a.get("POPULATE")))
    el.append([e.get("name"),e.get("value"),e.get("package"),float(e.get("x")),float(e.get("y")),e.get("rot") or "R0",a.get("POPULATE"),a.get("MF"),a.get("MPN")])
v=[[float(v.get("x")),float(v.get("y")),float(v.get("drill"))] for s in b.find("signals") for v in s.findall("via")]
json.dump(dict(el=el,pk=P,via=v),open(O,"w"),separators=(",",":"))
print("not populated:",no); print(len(v),"vias",len(el),"elements")
for e in el:
    if not e[5].startswith("M") and e[3]<14.5: print("top left",e[:6])
for q in sorted({(e[2],e[1],e[7],e[8]) for e in el if e[2] not in("R0402","C0402")},key=str): print(q)
