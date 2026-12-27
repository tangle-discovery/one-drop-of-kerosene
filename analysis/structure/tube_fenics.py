"""Tube crown at the throat in FEniCSx: gmsh unstructured triangles, P2 temperature (Newton) then P2 plane-strain thermoelasticity. Loads read from tube_load.json."""
import json, sys, os, numpy as np, gmsh, ufl
from mpi4py import MPI
from petsc4py import PETSc
from dolfinx import fem, io, default_scalar_type as dst
from dolfinx.io import gmsh as gio
from dolfinx.fem.petsc import LinearProblem
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE); L=json.load(open(HERE+'/tube_load.json')); X=L['X']
def run(nt):
    ro,ri=L['ro'],L['ri']; h=(ro-ri)/nt; gmsh.initialize(); gmsh.option.setNumber('General.Terminal',0); g=gmsh.model.geo
    pol=lambda r,d:g.addPoint(r*np.sin(np.radians(d)),r*np.cos(np.radians(d)),0,h); c=g.addPoint(0,0,0,h); A=[0,82,90,98,150,180]
    o=[pol(ro,a) for a in A]; i=[pol(ri,a) for a in (0,90,180)]
    ao=[g.addCircleArc(o[k],c,o[k+1]) for k in range(5)]; ai=[g.addCircleArc(i[k],c,i[k+1]) for k in range(2)]; l0=g.addLine(i[0],o[0]); l1=g.addLine(i[2],o[-1])
    s=g.addPlaneSurface([g.addCurveLoop([l0]+ao+[-l1,-ai[1],-ai[0]])]); g.synchronize(); gmsh.model.addPhysicalGroup(2,[s],1)
    for t,q in enumerate(([l0,l1],[ao[0]],[ao[1]],[ao[2]],[ao[3]],[ao[4]],ai),10): gmsh.model.addPhysicalGroup(1,q,t)
    gmsh.model.mesh.generate(2); gmsh.model.mesh.setOrder(2); md=gio.model_to_mesh(gmsh.model,MPI.COMM_WORLD,0,gdim=2); gmsh.finalize(); m,ft=md.mesh,md.facet_tags
    ds=ufl.Measure('ds',m,subdomain_data=ft,metadata=dict(quadrature_degree=8)); dx=ufl.Measure('dx',m,metadata=dict(quadrature_degree=6)); x=ufl.SpatialCoordinate(m); n=ufl.FacetNormal(m)
    def table(T,xs,ys):     # piecewise-linear property as ufl
        e=ys[0]
        for a,b,p,q in zip(xs[:-1],xs[1:],ys[:-1],ys[1:]): e=ufl.conditional(ufl.ge(T,a),p+(q-p)*(T-a)/(b-a),e)
        return e
    V=fem.functionspace(m,('CG',2)); T=fem.Function(V); T.x.array[:]=600.; u,v=ufl.TrialFunction(V),ufl.TestFunction(V)
    w=ufl.sqrt(ufl.max_value(x[1]/ufl.sqrt(x[0]**2+x[1]**2),0)); hot=ds((11,12)); cold=ds(16)
    for _ in range(12):
        k=table(T,X['Ta'],X['k']); a=k*ufl.dot(ufl.grad(u),ufl.grad(v))*dx+L['U']*w*u*v*hot+L['hc']*u*v*cold; b=L['U']*w*L['Taw']*v*hot+L['hc']*L['Tb']*v*cold
        Tn=LinearProblem(a,b,petsc_options_prefix='t_',petsc_options=dict(ksp_type='preonly',pc_type='lu')).solve(); d=abs(Tn.x.array-T.x.array).max(); T.x.array[:]=Tn.x.array
        if d<1e-7: break
    W=fem.functionspace(m,('CG',2,(2,))); u,v=ufl.TrialFunction(W),ufl.TestFunction(W); E=table(T,X['T'],X['E']); nu=X['nu']; al=table(T,X['Ta'],X['a']); eth=al*(T-L['T0'])
    lam=E*nu/(1+nu)/(1-2*nu); mu=E/2/(1+nu); eps=lambda q:ufl.sym(ufl.grad(q)); I=ufl.Identity(2)
    a=ufl.inner(lam*ufl.tr(eps(u))*I+2*mu*eps(u),eps(v))*dx; b=(3*lam+2*mu)*eth*ufl.tr(eps(v))*dx-L['pc']*ufl.dot(n,v)*ds(16)-L['pg']*ufl.dot(n,v)*ds((11,12))
    bc=[]
    for tags,c in (((10,),0),((12,13),0),((15,),1)):
        for t in tags: bc.append(fem.dirichletbc(dst(0),fem.locate_dofs_topological(W.sub(c),1,ft.find(t)),W.sub(c)))
    U=LinearProblem(a,b,bcs=bc,petsc_options_prefix='u_',petsc_options=dict(ksp_type='preonly',pc_type='lu')).solve()
    S2=(lam*ufl.tr(eps(U))-(3*lam+2*mu)*eth)*I+2*mu*eps(U); szz=lam*ufl.tr(eps(U))-(3*lam+2*mu)*eth
    Q=fem.functionspace(m,('CG',2)); q,z=ufl.TrialFunction(Q),ufl.TestFunction(Q)
    pr=lambda f:LinearProblem(q*z*dx,f*z*dx,petsc_options_prefix='p_',petsc_options=dict(ksp_type='preonly',pc_type='lu')).solve()
    F=[pr(f) for f in (S2[0,0],S2[1,1],szz,S2[0,1])]; P=Q.tabulate_dof_coordinates(); out={}
    for nm,R in (('outer',ro),('inner',ri)):
        j=np.argmin(abs(P[:,0])+abs(P[:,1]-R)); s=[f.x.array[j] for f in F]; out[nm]=dict(T=float(T.x.array[j]),hoop=s[0]/1e6,axial=s[2]/1e6,vm=(.5*((s[0]-s[1])**2+(s[1]-s[2])**2+(s[2]-s[0])**2)+3*s[3]**2)**.5/1e6)
    j=np.where((abs(P[:,0])<1e-10)&(P[:,1]>0))[0]; j=j[np.argsort(P[j,1])]; y=P[j,1]; out['membrane_hoop']=float(np.trapezoid(F[0].x.array[j],y)/(y[-1]-y[0]))/1e6; out['dofs']=W.dofmap.index_map.size_global*2
    return out
if __name__=='__main__':
    ns=[int(a) for a in sys.argv[1:]] or [2,4,8]; r={str(n):run(n) for n in ns}
    [print(k,json.dumps(v)) for k,v in r.items()]; json.dump(r,open(os.environ.get('F1_WORK','/tmp/f1work')+'/tube_fenics.json','w'))
