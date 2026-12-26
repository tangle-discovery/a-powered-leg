#include "fvCFD.H"
extern "C" void airTensors(const Foam::Time&,const Foam::fvMesh&);
int main(int argc,char*argv[])
{
#include "setRootCase.H"
#include "createTime.H"
#include "createMesh.H"
    airTensors(runTime,mesh); return 0;
}
