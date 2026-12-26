"""Simple solid of the ribbed shin field for flow runs, not the final part. python v2/field/field_solid.py 0 (ribs flush with the skin) or 3 (3 mm proud)"""
import sys,os; sys.path.insert(0,"v2"); src=open("v2/covers.py").read().split("# ==== the pieces")[0]; __file__=os.path.abspath("v2/covers.py"); exec(src.replace("def stage(f)","def _s(f)"))
import trimesh
IN=7.; OUT=float(sys.argv[1]); NAME=f"v2/field/shin_field_ribs{6+OUT:g}.stl"; Z=(152.,280.); f=skin(1); cs=rnd(between(*Z,IN),5.)
print("outline cm2",round(cs.area()/100,1),"half width at 160, 200, 240, 275:",[round(float(ue(z)-IN),1) for z in(160,200,240,275)])
R=many2([(rect(200,z-.75,z+.75)^cs) for z in np.arange(Z[0]+4,Z[1]-2,6.)]) if False else None
rs=[rect(200,z-.75,z+.75)^cs for z in np.arange(Z[0]+3,Z[1]-2,6.)]; print("ribs",len(rs))
m=many([wrap(plate(cs,-8.5,-5.9),f)]+[wrap(plate(r,-6.1,OUT,0.,.5),f) for r in rs]); me=m.to_mesh(); V=np.asarray(me.vert_properties)[:,:3]; T=np.asarray(me.tri_verts)
print("volume cm3",round(m.volume()/1000,1),"g",round(m.volume()*2.7e-3),"box",[round(float(v),1) for v in m.bounding_box()],"solids",len(m.decompose()))
trimesh.Trimesh(V,T,process=False).export(NAME); print("watertight",trimesh.load(NAME).is_watertight)
