# Truth for boxes_a_hair_apart.rs (PF942), run with `python3 boxes_a_hair_apart.py`.
# B's axes are those `Frame::new` makes from the case's origin, z and x hint (made unit and
# orthogonal in f64), so this measures the blocks the test builds.
# Exact volumes of two blocks, their intersection, union and differences, by clipping each
# face polygon with the other planes in rational arithmetic (inputs as exact binary fractions).
from fractions import Fraction as F
import math
def fr(x): return F(x)
A=dict(o=[0.0,0.0,0.0],x=[1.0,0.0,0.0],y=[0.0,1.0,0.0],z=[0.0,0.0,1.0],s=[7.685332536139674,8.590271177899252,7.66034349155276])
B=dict(o=[3.9531095494815816e-6,6.64755169843545e-6,-1.142051176250547e-5],x=[0.9999999999575488,-5.602838324909249e-6,7.315103352047669e-6],y=[5.602866748035579e-6,0.9999999999767554,-3.885525241276593e-6],z=[-7.315081581907896e-6,3.885566226660978e-6,0.999999999965696],s=[7.685332536139674,8.590271177899252,7.66034349155276])
dot=lambda a,b:sum(x*y for x,y in zip(a,b)); sub=lambda a,b:[x-y for x,y in zip(a,b)]
cr=lambda a,b:[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
def blk(b):
    # the box is spanned by the given axes exactly as stated (the axes are not exactly orthonormal in binary)
    o=[fr(v) for v in b['o']]; ax=[[fr(v) for v in b[k]] for k in 'xyz']; s=[fr(v) for v in b['s']]
    corner=lambda i,j,k:[o[m]+i*s[0]*ax[0][m]+j*s[1]*ax[1][m]+k*s[2]*ax[2][m] for m in range(3)]
    faces=[]
    # each face: polygon (ccw outward) and plane (n, d) with n.x <= d inside
    for d in range(3):
        e1,e2=[(1,2),(2,0),(0,1)][d]
        for hi in (0,1):
            def c(a,b_):
                idx=[0,0,0]; idx[d]=hi; idx[e1]=a; idx[e2]=b_; return corner(*idx)
            poly=[c(0,0),c(1,0),c(1,1),c(0,1)]
            if not hi: poly=poly[::-1]
            n=cr(sub(poly[1],poly[0]),sub(poly[2],poly[0]))
            faces.append((poly,n,dot(n,poly[0])))
    return faces
def clip(poly,n,d):
    out=[]
    for i,p in enumerate(poly):
        q=poly[(i+1)%len(poly)]; a=dot(n,p)-d; b=dot(n,q)-d
        if a<=0: out.append(p)
        if (a<0<b) or (b<0<a):
            t=a/(a-b); out.append([u+t*(v-u) for u,v in zip(p,q)])
    return out
def parts(fs,others,flip=False):
    # parts of faces fs inside (or outside, flip) the solid bounded by others
    res=[]
    for poly,n,d in fs:
        if not flip:
            p=poly
            for _,m,e in others:
                if p: p=clip(p,m,e)
            if len(p)>=3: res.append((p,n))
        else:
            # outside = union over j of (inside all earlier planes, outside plane j)
            for j,(_,m,e) in enumerate(others):
                p=clip(poly,[-c for c in m],-e)
                for _,m2,e2 in others[:j]:
                    if p: p=clip(p,m2,e2)
                if len(p)>=3: res.append((p,n))
    return res
def vol_area(ps,sign=1):
    V=F(0); A=0.0
    for p,n in ps:
        s=[F(0)]*3
        for a,b in zip(p[1:],p[2:]): s=[x+y for x,y in zip(s,cr(sub(a,p[0]),sub(b,p[0])))]
        V+=sign*dot(s,p[0])/6; A+=math.sqrt(float(dot(s,s)))/2
    return V,A
fa,fb=blk(A),blk(B)
va,aa=vol_area([(p,n) for p,n,_ in fa]); vb,ab=vol_area([(p,n) for p,n,_ in fb])
vi,ai=vol_area(parts(fa,fb)+parts(fb,fa))
vab,aab=vol_area(parts(fa,fb,True)+parts(fb,fa,True,),1)  # union boundary
vd,ad=vol_area(parts(fa,fb,True)+[(p,[-c for c in n]) for p,n in parts(fb,fa)],1)
# a-b boundary: a's faces outside b, b's faces inside a reversed (volume sign handled by reversing order)
def rev(ps): return [(p[::-1],[-c for c in n]) for p,n in ps]
vd,ad=vol_area(parts(fa,fb,True)+rev(parts(fb,fa)))
ve,ae=vol_area(parts(fb,fa,True)+rev(parts(fa,fb)))
f=lambda x:"%.12f"%float(x)
print('a',f(va),aa,'b',f(vb),ab)
print('a&b',f(vi),'%.12f'%ai,'a|b',f(vab),'%.12f'%aab,'check',f(va+vb-vi))
print('a-b',f(vd),'%.12f'%ad,'check',f(va-vi),'b-a',f(ve),'%.12f'%ae,'check',f(vb-vi))
