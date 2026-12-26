// A correct transpose of tensor fields, to stand before the one in the packaged OpenFOAM 2412 (conda-forge h946d6a9_1). Nothing else is replaced.
#include "fvCFD.H"
namespace airfix
{
    Foam::tmp<Foam::volTensorField> a(const Foam::tmp<Foam::volTensorField>& t){ return Foam::T(t); }
    Foam::tmp<Foam::volTensorField> b(const Foam::volTensorField& t){ return Foam::T(t); }
}
