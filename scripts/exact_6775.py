"""Exact finite algebra checks for the sparse packing. Standard Python only."""
from fractions import Fraction as F
from itertools import product


class Poly:
    """Sparse ordinary polynomials with rational coefficients."""
    def __init__(self, terms):
        if isinstance(terms, dict):
            self.values={key:v for key,v in terms.items() if v}
        elif isinstance(terms, str):
            self.values={(terms,):1}
        else:
            self.values={():terms} if terms else {}

    def __add__(self, other):
        if not isinstance(other, Poly):
            other=Poly(other)
        sums=self.values.copy()
        for key,val in other.values.items():
            sums[key]=sums.get(key,0)+val
        return Poly(sums)

    __radd__=__add__

    def __neg__(self):
        return self*(-1)

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return other+(-self)

    def __mul__(self, other):
        if not isinstance(other, Poly):
            other=Poly(other)
        result={}
        for a,x in self.values.items():
            for b,y in other.values.items():
                key=tuple(sorted(a+b))
                result[key]=result.get(key,0)+x*y
        return Poly(result)

    __rmul__=__mul__

    def __pow__(self, n):
        out=Poly(1)
        for _ in range(n):
            out=out*self
        return out

    def check(self):
        assert not self.values, self.values


def strip():
    # Parameterize the larger factor by L=2*t^2, where t>1 and
    # 2(r+1)=t^2+t^-2. Multiply through by t^2 to remove denominators.
    x,y,z,t,drift=map(Poly,('x','y','z','t','drift'))
    rnum=F(1,2)*(t**2-1)**2
    loss=(y-x)**2+(z-y)**2+4*drift*y*(x+z)
    residual=t**2*(-2*loss+(z-x)**2)+4*(2*drift*t**2+rnum)*y*(x+z)
    (residual+(x+z-2*t**2*y)*(t**2*(x+z)-2*y)).check()
    z=2*t**2*y-x
    left,right=map(Poly,('left','right'))
    minus=-(x+y)*left
    plus=-(z+y)*right
    u=-(y-x)*left-(z-y)*right
    v=plus-minus
    odd=(2*t**2+rnum)*u-rnum*v+t**2*(z-x)*(left+right)
    (odd-(t**4-1)*y*(left-right)).check()
    c,d,e,p,q=map(Poly,'c d e p q'.split())
    # c, d, e are two-step coefficients starting i-2, i-1, i.
    short=lambda f,g,h: (p*t**2-(2*t**2+rnum)*(f+g))*(h-y) - (q*t**2+rnum*(f+g))*(h+y)
    stress=short(c,d,x)+short(d,e,z)+t**2*(c*(2*t**2*x-2*y)+e*(2*t**2*z-2*y))
    expected=t**2*((p-q)*2*t**2-2*(p+q))*y+(t**4-1)*(c*x-2*t**2*d*y+e*z)
    (stress-expected).check()
    print('Verified strip polynomial, odd velocities and stress with symbolic order.')


def joint():
    r,s,u,p,q,lam,mu=map(Poly,'R S u p q lambda mu'.split())
    y,y0,c,c0,w,v,b,k,d,j=map(Poly,'y y0 c c0 w v b k d j'.split())
    for e,t,h in product([-1,1], repeat=3):
        def bar(l,normal):
            vx=c0+t*c+t*l*k+h*u*y-h*e*mu*v
            vy=-l*u*c-y0-e*y-e*h*b
            vz=d+l*w-h*lam*y-h*e*v
            return (l*s*u-e*r)*vx+(t*s-h*r*u)*vy+normal*vz+t*j
        expanded=(p*d+e*(-r*c0+r*u*b)+t*(-s*y0+s*u*k+s*u*mu*v+j)
                  -e*t*(1+u**2)*(r*c+s*y)+h*(r*u*y0+r*k+r*mu*v-p*lam*y)
                  -e*h*p*v+e*t*h*(-s*u*c0-s*b-p*w))
        (bar(-e*t*h,p)-expanded).check()
    for e,t in product([-1,1],repeat=2):
        h=t
        c0=u*b
        d=v=Poly(0)
        j=s*y0-s*u*k
        # Substitute p*w and R*k without dividing by either parameter.
        eq = p*bar(e,q)
        claim=(-e*s*(p*(1-u**2)+q*(1+u**2))*b+
               t*p*(2*r*u*y0-(p+q)*lam*y)
               -e*t*p*(1-u**2)*(r*c+s*y))
        (eq-claim-e*q*(p*w+s*(1+u**2)*b)+t*p*(r*k-p*lam*y+r*u*y0)).check()
    print('Verified all mixed and near sign equations symbolically.')


def geometry():
    # The interval 0.44948<kappa<0.44950 follows by squaring.
    lo,hi=F(44948,100000),F(44950,100000)
    assert (4+2*lo)**2<24<(4+2*hi)**2
    min_f=F(1,2)-hi**2/72
    min_g=F(1,2)-(1-lo)**2/72
    for k,table in enumerate([1005,1510,1510,1017,1330,1160,1670,1680],1):
        f,g=k%6,k%4
        lower=F(k*k,72)+min_f*f*(6-f)/5+min_g*g*(4-g)/3
        assert lower > F(table,1000), (k,lower)
    assert F(1,2)+min_g+F(144,100)**2/72>1
    assert F(2,3)+min_g>1
    assert F(2,3)+(8-2*hi)**2/72>1
    print('Verified the dimension-12 flat distance table and remaining bounds.')


def dimensions():
    # Clear the denominators at ell=6+x. Nonnegative coefficients give
    # inequalities for all admissible numbers of weight-one vertices.
    n=6+Poly('x')
    for h in [1,2]:
        if h==1:
            den=n*(n-1)
            a=Poly(0)
            e=2*(n-1)
            b=n-4
            lower=2*(den-e)
            tests=[3*(n-1)*b-den]
        else:
            den=25*n*(n+2)*(n-1)
            a=52*n*(n-1)
            e=2*(25*n-2)*(n-1)
            b=25*n*(n+2)-8*(25*n-2)
            lower=2*(den-a)
            tests=[a-e,37*den-150*e,75*(n-1)*b-den,
                   6*(n+2)*(n+4)-75*(n-1)-1,50*lower-74*den]
        tests.extend([b,e-b,2*e-a-b,n*den-4*lower,
                      2*(den-b)-lower,2*(den-e)-lower])
        for test in tests:
            assert all(val>=0 for val in test.values.values()),test.values
        # The two group means in the quadratic form.
        (n*e - 2*(den-(h-1)*a)).check()
        ((n-1)*b - (den-2*h*e)).check()
        for j in range(h+1):
            k=2-j
            ((den*k-b*k*(k-1)+den*j-a*j*(j-1)-2*e*j*k)-
             2*(den-[b,e,a][j])).check()
    assert F(148,100)*F(497,1000)>1-F(8,30)
    print('Verified the weighted-simplex inequalities for symbolic group sizes.')


if __name__=='__main__':
    strip()
    joint()
    geometry()
    dimensions()
