"""Disc in FEniCSx: gmsh triangles, P2 axisymmetric thermoelasticity. Loads from disc_load.json."""
import json, os, sys, numpy as np, gmsh, ufl
from mpi4py import MPI
from dolfinx import fem, default_scalar_type as dst
from dolfinx.io import gmsh as gio
from dolfinx.fem.petsc import LinearProblem
H=os.path.dirname(os.path.abspath(__file__)); L=json.load(open(H+'/disc_load.json')); M=L['M']
def run(h):
    P=L['prof']; gmsh.initialize(); gmsh.option.setNumber('General.Terminal',0); g=gmsh.model.geo
    top=[g.addPoint(r,t/2,0,h) for r,t in P]; bot=[g.addPoint(r,-t/2,0,h) for r,t in P]; mid0=g.addPoint(P[0][0],0,0,h)
    lt=[g.addLine(a,b) for a,b in zip(top[:-1],top[1:])]; lb=[g.addLine(a,b) for a,b in zip(bot[:-1],bot[1:])]; rim=g.addLine(bot[-1],top[-1]); b1=g.addLine(top[0],mid0); b2=g.addLine(mid0,bot[0])
    s=g.addPlaneSurface([g.addCurveLoop(lb+[rim]+[-x for x in lt[::-1]]+[b1,b2])]); g.synchronize(); gmsh.model.addPhysicalGroup(2,[s],1); gmsh.model.addPhysicalGroup(1,[rim],2)
    gmsh.model.mesh.generate(2); md=gio.model_to_mesh(gmsh.model,MPI.COMM_WORLD,0,gdim=2); gmsh.finalize(); m,ft=md.mesh,md.facet_tags
    x=ufl.SpatialCoordinate(m); r=x[0]; ds=ufl.Measure('ds',m,subdomain_data=ft); dx=ufl.Measure('dx',m,metadata=dict(quadrature_degree=6))
    def tab(T,xs,ys):
        e=ys[0]
        for a,b,p,q in zip(xs[:-1],xs[1:],ys[:-1],ys[1:]): e=ufl.conditional(ufl.ge(T,a),p+(q-p)*(T-a)/(b-a),e)
        return e
    a0,b0=P[0][0],P[-1][0]; T=500+390*((r-a0)/(b0-a0))**2; E=tab(T,M['T'],M['E']); nu=M['nu']; eth=tab(T,M['Ta'],M['a'])*(T-L['T0']); lam=E*nu/(1+nu)/(1-2*nu); mu=E/2/(1+nu)
    W=fem.functionspace(m,('CG',2,(2,))); u,v=ufl.TrialFunction(W),ufl.TestFunction(W)
    eps=lambda q:ufl.as_tensor([[q[0].dx(0),0,.5*(q[0].dx(1)+q[1].dx(0))],[0,q[0]/r,0],[.5*(q[0].dx(1)+q[1].dx(0)),0,q[1].dx(1)]]); I=ufl.Identity(3)
    a=ufl.inner(lam*ufl.tr(eps(u))*I+2*mu*eps(u),eps(v))*r*dx; b=((3*lam+2*mu)*eth*ufl.tr(eps(v))+M['rho']*L['omega']**2*r*v[0])*r*dx+L['p']*v[0]*r*ds(2)
    d=fem.locate_dofs_geometrical((W.sub(1),W.sub(1).collapse()[0]),lambda q:(abs(q[0]-a0)<1e-9)&(abs(q[1])<1e-9)); z=fem.Function(W.sub(1).collapse()[0])
    U=LinearProblem(a,b,bcs=[fem.dirichletbc(z,d,W.sub(1))],petsc_options_prefix='d_',petsc_options=dict(ksp_type='preonly',pc_type='lu')).solve()
    S=lam*ufl.tr(eps(U))*I+2*mu*eps(U)-(3*lam+2*mu)*eth*I; Q=fem.functionspace(m,('CG',2)); q,w=ufl.TrialFunction(Q),ufl.TestFunction(Q)
    pr=lambda f:LinearProblem(q*w*dx,f*w*dx,petsc_options_prefix='p_',petsc_options=dict(ksp_type='preonly',pc_type='lu')).solve().x.array
    X=Q.tabulate_dof_coordinates(); sr,st=pr(S[0,0]),pr(S[1,1]); at=lambda R:np.argmin(abs(X[:,0]-R)+abs(X[:,1])); A=fem.assemble_scalar(fem.form(S[1,1]*dx))/fem.assemble_scalar(fem.form(fem.Constant(m,dst(1))*dx))
    V=W.tabulate_dof_coordinates(); k=np.argmin(abs(V[:,0]-b0)+abs(V[:,1])); return dict(bore_hoop=st[at(a0)]/1e6,web_radial=sr[at(.2032)]/1e6,web_hoop=st[at(.2032)]/1e6,rim_hoop=st[at(b0)]/1e6,avg_hoop=A/1e6,rim_growth_mm=U.x.array[2*k]*1e3,dofs=2*len(V))
if __name__=='__main__':
    r={str(h):run(h) for h in ([float(a) for a in sys.argv[1:]] or [.012,.006,.003])}; [print(k,json.dumps(v)) for k,v in r.items()]; json.dump(r,open(os.environ.get('F1_WORK','/tmp/f1work')+'/disc_fenics.json','w'))
