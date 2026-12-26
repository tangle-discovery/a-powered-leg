"""Keys for shapes that are kept on disk between runs. A kept shape may be used again only while nothing it was made from has changed.
    import keep
    f=f"{DIR}/{name}_{keep.key(fn,*args)}.brep"
    if keep.ON and os.path.exists(f): ...                 V2_KEEP=0 switches every keeping off: ./rebuild.sh sets it
key() covers: the whole text of kit.py, layout.py and of every other file of v2/ (or of the running script's own folder) that the running script has brought in, the function, every function and number of its own file that it reaches, and its arguments.
A file that a shape reads (a neighbour's mesh, a list of ways) is not seen by itself: name it, key(fn,*args,files=[..]).
Whoever keeps anything a different way is checked by order/tests/test_keep.py: it changes kit.py and asks for a new shape."""
import os,sys,types,hashlib,functools
ON=os.environ.get("V2_KEEP","1")!="0"; H=os.path.dirname(os.path.abspath(__file__))
def ours(f):
    """does this file belong to the drawing? this folder, and the folder of the running script, so that a draft kept elsewhere is followed too"""
    m=getattr(sys.modules.get("__main__"),"__file__",None); return os.path.dirname(os.path.abspath(f)) in {H,os.path.dirname(os.path.abspath(m)) if m else H}
def _text(f):
    with open(f,"rb") as h: return h.read()
def stamp():
    """the text of kit.py, layout.py and of all other files of this folder that are in use, but not of the running script"""
    F={H+"/kit.py",H+"/layout.py"}
    for n,m in list(sys.modules.items()):
        f=getattr(m,"__file__",None)
        if n!="__main__" and f and ours(f): F.add(os.path.abspath(f))
    h=hashlib.sha256(); [h.update(os.path.basename(f).encode()+_text(f)) for f in sorted(F)]; return h.hexdigest()
def _code(c,g,seen): return c.co_code.hex()+"".join(_code(k,g,seen) if isinstance(k,types.CodeType) else repr(sorted(map(repr,k)) if isinstance(k,frozenset) else k) for k in c.co_consts)+"".join(n+":"+deep(g[n],seen) if n in g else n for n in c.co_names)
def deep(o,seen=None):
    """a text that changes when o, or anything of the same file that it reaches, changes"""
    seen=set() if seen is None else seen; o=getattr(o,"__wrapped__",o)
    if isinstance(o,functools.partial): return "partial"+deep(o.func,seen)+deep(o.args,seen)+deep(o.keywords,seen)
    if isinstance(o,types.FunctionType):
        if o in seen: return o.__name__
        if not ours(o.__code__.co_filename): return o.__module__+"."+o.__qualname__      # a library: setup.sh pins it
        seen.add(o); return _code(o.__code__,o.__globals__,seen)+deep(o.__defaults__ or (),seen)+deep(o.__kwdefaults__ or {},seen)+"".join(deep(c.cell_contents,seen) for c in (o.__closure__ or ()) if _full(c))
    if isinstance(o,(int,float,complex,str,bytes,bool,type(None))): return repr(o)
    if isinstance(o,(list,tuple)): return "["+",".join(deep(x,seen) for x in o)+"]"
    if isinstance(o,(set,frozenset)): return "{"+",".join(sorted(deep(x,seen) for x in o))+"}"
    if isinstance(o,dict): return "{"+",".join(deep(k,seen)+":"+deep(v,seen) for k,v in o.items())+"}"
    if type(o).__module__.startswith("numpy") and hasattr(o,"tobytes"): return str(getattr(o,"dtype",""))+str(getattr(o,"shape",""))+hashlib.sha256(o.tobytes()).hexdigest()
    if isinstance(o,(types.ModuleType,type,types.BuiltinFunctionType)): return getattr(o,"__name__","?")
    if hasattr(o,"wrapped"): return _shape(o)
    return type(o).__name__
def _full(c):
    try: c.cell_contents; return True
    except ValueError: return False
def _shape(o):
    """a solid or a place that lies ready in the file: its measures, not its address in memory"""
    try:
        if type(o).__name__=="Location": return repr([round(v,7) for q in(o.position,o.orientation) for v in q])
        b=o.bounding_box(); return type(o).__name__+repr([round(float(v),5) for v in(*b.min,*b.max,getattr(o,"volume",0),getattr(o,"area",0))])
    except Exception: return type(o).__name__
def key(fn,*args,files=()):
    h=hashlib.sha256((stamp()+deep(fn)+deep(args)).encode()); [h.update(_text(f) if os.path.exists(f) else b"none") for f in files]; return h.hexdigest()[:20]
