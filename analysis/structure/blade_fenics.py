"""Blade airfoil in FEniCSx: gmsh tetrahedra, P2 elasticity. Section and loads from blade_load.json."""
import json, os, sys, numpy as np, gmsh, ufl
from mpi4py import MPI
from dolfinx import fem, default_scalar_type as dst
from dolfinx.io import gmsh as gio
from dolfinx.fem.petsc import LinearProblem
H=os.path.dirname(os.path.abspath(__file__)); L=json.load(open(H+'/blade_load.json'))
def run(h):
    gmsh.initialize(); gmsh.option.setNumber('General.Terminal',0); g=gmsh.model.occ; lo=[g.addPoint(x,y,L['r0'],h) for x,y in L['lower']]; up=[g.addPoint(x,y,L['r0'],h) for x,y in L['upper']]
    a=g.addSpline(lo); b=g.addSpline(up); c=g.addLine(lo[-1],up[-1]); d=g.addLine(lo[0],up[0]); s=g.addPlaneSurface([g.addCurveLoop([a,c,-b,-d])]); v=g.extrude([(2,s)],0,0,L['H']); g.synchronize()
    gmsh.model.addPhysicalGroup(3,[v[1][1]],1); gmsh.model.addPhysicalGroup(2,[s],1); gmsh.model.addPhysicalGroup(2,[v[0][1]],2); gmsh.model.addPhysicalGroup(2,[v[2][1]],3)
    gmsh.option.setNumber('Mesh.MeshSizeMax',h); gmsh.model.mesh.generate(3); md=gio.model_to_mesh(gmsh.model,MPI.COMM_WORLD,0,gdim=3); gmsh.finalize(); m,ft=md.mesh,md.facet_tags
    ds=ufl.Measure('ds',m,subdomain_data=ft); dx=ufl.dx(m); x=ufl.SpatialCoordinate(m); n=ufl.FacetNormal(m); W=fem.functionspace(m,('CG',2,(3,))); u,w=ufl.TrialFunction(W),ufl.TestFunction(W)
    E,nu=L['E'],L['nu']; lam=E*nu/(1+nu)/(1-2*nu); mu=E/2/(1+nu); e=lambda q:ufl.sym(ufl.grad(q)); S=lambda q:lam*ufl.tr(e(q))*ufl.Identity(3)+2*mu*e(q)
    At=fem.assemble_scalar(fem.form(fem.Constant(m,dst(1))*ds(2))); f=L['rho']*L['omega']**2; b=f*(x[1]*w[1]+x[2]*w[2])*dx+L['F_sh']/At*w[2]*ds(2)-L['pg']*ufl.dot(n,w)*ds(3)
    U=LinearProblem(ufl.inner(S(u),e(w))*dx,b,bcs=[fem.dirichletbc(np.zeros(3),fem.locate_dofs_topological(W,2,ft.find(1)),W)],petsc_options_prefix='b_',petsc_options=dict(ksp_type='preonly',pc_type='cholesky',pc_factor_mat_solver_type='mumps')).solve()
    Q=fem.functionspace(m,('CG',2)); q,z=ufl.TrialFunction(Q),ufl.TestFunction(Q); zz=LinearProblem(q*z*dx,S(U)[2,2]*z*dx,petsc_options_prefix='p_',petsc_options=dict(ksp_type='cg',pc_type='jacobi',ksp_rtol=1e-10)).solve().x.array
    X=Q.tabulate_dof_coordinates(); r=L['r0']+.35*L['H']; lev=abs(X[:,2]-r)<max(h*.35,4e-4)
    # linear section fit at the level: sample min and max of a least-squares field in (1,z)
    ed=lev&(abs(abs(X[:,0])-L['c']/2)<h*.3); lo=lev&(abs(X[:,0])<h*.6)&(X[:,1]>L['ymid']-h*.1)
    return dict(max_zz=float(zz[ed&(X[:,1]<L['yedge']+3e-4)].mean()/1e6),min_zz=float(zz[lo].mean()/1e6),dofs=3*len(X))
if __name__=='__main__':
    r={str(h):run(h) for h in ([float(a) for a in sys.argv[1:]] or [.008,.005,.0035])}; [print(k,json.dumps(v)) for k,v in r.items()]; json.dump(r,open(os.environ.get('F1_WORK','/tmp/f1work')+'/blade_fenics.json','w'))
