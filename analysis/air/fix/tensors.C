// tensors.C: every tensor-field function the flow solvers lean on, asked of the packaged libraries and compared entry by entry with the same thing done one cell at a time.
// Built as a library that loads behind the package's own, so that each call lands in the packaged code where the package has it. AIR_OWN=1 (see tensors.sh) turns the order round.
#include "fvCFD.H"
#include "Random.H"
#include <dlfcn.h>
template<class F,class G> void test(const char* n,const F& r,G one)
{
    typedef typename F::value_type V; label bad=0; scalar worst=0; label nc=pTraits<V>::nComponents; labelList e(nc,Zero); V a0(Zero),b0(Zero);
    auto look=[&](const V& a,const V& b){ bool w=false; for(direction c=0;c<nc;c++){ scalar d=mag(component(a,c)-component(b,c))/(mag(component(b,c))+1); if(d>1e-9){ e[c]++; w=true; } worst=max(worst,d); } if(w&&!bad++){ a0=a; b0=b; } };
    forAll(r.primitiveField(),i) look(r.primitiveField()[i],one(i,-1)); forAll(r.boundaryField(),p) forAll(r.boundaryField()[p],i) look(r.boundaryField()[p][i],one(i,p));
    reduce(bad,sumOp<label>()); reduce(worst,maxOp<scalar>()); Info<<(bad?"WRONG ":"right ")<<n; if(bad) Info<<"  places "<<bad<<"  times each entry is wrong "<<e<<"  first: got "<<a0<<" should be "<<b0; Info<<endl;
}
extern "C" void airTensors(const Time& runTime,const fvMesh& mesh)
{
    Random rnd(7+Pstream::myProcNo()); auto mk=[&](const char* n){ volTensorField* f=new volTensorField(IOobject(n,runTime.timeName(),mesh),mesh,dimensionedTensor(dimless,Zero)); auto t=[&]{ tensor q; for(direction c=0;c<9;c++) q[c]=rnd.sample01<scalar>()*2-1; return q+4*tensor::I; }; forAll(*f,i) (*f)[i]=t(); forAll(mesh.boundary(),p) forAll(f->boundaryFieldRef()[p],i) f->boundaryFieldRef()[p][i]=t(); return f; };
    const volTensorField& a=*mk("a"); const volTensorField& b=*mk("b"); volVectorField v(IOobject("v",runTime.timeName(),mesh),mesh,dimensionedVector(dimless,Zero)); forAll(v,i) v[i]=vector(a[i][0],b[i][1],a[i][2]); forAll(mesh.boundary(),p) forAll(v.boundaryField()[p],i) v.boundaryFieldRef()[p][i]=vector(a.boundaryField()[p][i][0],1,2); const volSymmTensorField s("s",symm(b));
    auto A=[&](label i,label p){ return p<0?a[i]:a.boundaryField()[p][i]; }; auto B=[&](label i,label p){ return p<0?b[i]:b.boundaryField()[p][i]; }; auto SS=[&](label i,label p){ return p<0?s[i]:s.boundaryField()[p][i]; }; auto VV=[&](label i,label p){ return p<0?v[i]:v.boundaryField()[p][i]; };
    auto ta=[&]{ return tmp<volTensorField>::New("ta",a); }; auto ts=[&]{ return tmp<volSymmTensorField>::New("ts",s); };      // a field that may be written over, as the solvers' own passing values are
#define ONE(f) { auto r=f(a); test(#f "(field)",r(),[&](label i,label p){ return f(A(i,p)); }); } { auto r=f(ta()); test(#f "(passing field)",r(),[&](label i,label p){ return f(A(i,p)); }); }
    ONE(T) ONE(symm) ONE(twoSymm) ONE(devSymm) ONE(devTwoSymm) ONE(skew) ONE(dev) ONE(dev2) ONE(inv) ONE(cof) ONE(sph) ONE(tr) ONE(det) ONE(magSqr) ONE(mag)
#define ONS(f) { auto r=f(ts()); test(#f "(passing symmetric field)",r(),[&](label i,label p){ return f(SS(i,p)); }); }
    ONS(dev) ONS(dev2) ONS(inv) ONS(tr) ONS(magSqr)
#define TWO(o) { auto r=a o b; test("a " #o " b",r(),[&](label i,label p){ return A(i,p) o B(i,p); }); } { auto r=ta() o b; test("passing a " #o " b",r(),[&](label i,label p){ return A(i,p) o B(i,p); }); } { auto r=b o ta(); test("b " #o " passing a",r(),[&](label i,label p){ return B(i,p) o A(i,p); }); }
    TWO(&&) TWO(&) TWO(+) TWO(-)
    { auto r=a&v; test("a & v",r(),[&](label i,label p){ return A(i,p)&VV(i,p); }); } { auto r=v&ta(); test("v & passing a",r(),[&](label i,label p){ return VV(i,p)&A(i,p); }); } { auto r=v*v; test("v v",r(),[&](label i,label p){ return VV(i,p)*VV(i,p); }); } { auto r=sqr(v); test("sqr(v)",r(),[&](label i,label p){ return sqr(VV(i,p)); }); }
    { auto r=dev2(T(ta())); test("dev2(T(passing field)), as in the friction term",r(),[&](label i,label p){ return dev2(A(i,p).T()); }); }
}
