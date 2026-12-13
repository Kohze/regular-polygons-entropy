"""Independent finite diagnostics for the entropy inequality. No numerical proof is claimed."""
import argparse
import csv
from pathlib import Path
from mpmath import mp

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled")
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--out", type=Path, default=Path("recomputed"))
out = parser.parse_args().out
out.mkdir(parents=True, exist_ok=True)
outputs = {}
def export(name, fields):
    file = (out/(name+".csv")).open("w", encoding="ascii", newline="")
    outputs[name] = file
    writer = csv.writer(file, lineterminator="\n")
    writer.writerow(fields.split())
    def row(*values):
        writer.writerow([mp.nstr(v,50) if isinstance(v,mp.mpf) else v for v in values])
    return row

polygon = export("polygons","id family budget vertices parameter A B N N_regular scaled_gap ratio upper_ratio")
vertex = export("vertices","id index x y probability")
cut = export("cuts","id i j mass probability entropy_bits")
grid = export("regular","budget N_regular scaled_cubic")
constant = export("constants","name value")
values = {}

mp.dps = 65
pi, log, sin, cos, exp = mp.pi, mp.log, mp.sin, mp.cos, mp.exp
ln2 = log(2)
kappa = mp.si(pi)/ln2
a = kappa/4
cubic = -pi*mp.zeta(3)/(4*ln2)
fmt = lambda v: mp.nstr(v, 12)

def h(p):
    return -(p*log(p)+(1-p)*mp.log1p(-p))/ln2

def regular(k):
    return pi*mp.tan(pi/(2*k))*sum(h(mp.mpf(j)/k)*sin(pi*j/k) for j in range(1,k))

def mass_sum(X, p, key):
    # For cuts between gaps i-1 and j-1, sum vertices i,...,j-1.
    n = len(X)
    dist = [[abs(x-y) for y in X] for x in X]
    total, check = mp.mpf('0'), mp.mpf('0')
    prefix = [mp.mpf('0')]
    for prob in p:
        prefix.append(prefix[-1]+prob)
    for i in range(n):
        for j in range(i+1, n):
            mass = (dist[i-1][j-1]+dist[i][j]-dist[i][j-1]-dist[i-1][j])/2
            assert mass >= -mp.mpf('1e-55')
            prob = prefix[j]-prefix[i]
            entropy = h(prob)
            cut(key,i,j,mass,prob,entropy)
            total += mass*entropy
            check += mass
    assert abs(check-pi) < mp.mpf('1e-53')
    return total

def measure(X, k, family, param=""):
    key = f"{family}-{k}" + ("" if param=="" else "-"+mp.nstr(param,5))
    assert key not in values
    n = len(X)
    edges = [X[(i+1)%n]-X[i] for i in range(n)]
    scale = 2*pi / sum(map(abs,edges))
    p = [mp.arg(edges[i]/edges[i-1])/(2*pi) for i in range(n)]
    assert min(p)>0 and abs(sum(p)-1)<mp.mpf('1e-55')
    ctr = sum(x*w for x,w in zip(X,p))
    X = [scale*(x-ctr) for x in X]
    r = pi/(k*sin(pi/k))
    err = []
    for i in range(n):
        normal = (-1j*edges[i]/abs(edges[i]))*exp(-1j*pi*p[i])
        err.append(k*(X[i]/normal-r))
    A = sum((k*v-1)**2*(k*v+2) for v in p)/k+mp.mpf(2)*(k-n)/k
    B = sum(v*abs(e)**2 for v,e in zip(p,err))
    beta2 = sum((k*v-1)**2 for v in p)/k
    b2 = sum(e.imag**2 for e in err)/k
    for i,(pt,weight) in enumerate(zip(X,p)):
        vertex(key,i,pt.real,pt.imag,weight)
    N = mass_sum(X,p,key)
    ref = regular(k)
    gap = k*k*(N-ref)
    ratio = "" if family=="regular" else gap/(A+B)
    upper = k*k*(pi-ref)/(A+B) if family=="segment" else ""
    polygon(key,family,k,n,param,A,B,N,ref,gap,ratio,upper)
    values[key] = ratio
    return N, A+B, beta2, b2

def vertices(k, family, eps):
    theta = [2*pi*i/k for i in range(k)]
    z = [exp(1j*t) for t in theta]
    if family == 'regular':
        return z
    if family == 'one':
        z[0] *= 1+eps/k**2
        return z
    if family == 'mode2':
        return [v*(1+(eps/k)*(-mp.tan(pi/k)/mp.tan(2*pi/k)*cos(2*t)+1j*sin(2*t)))
                for t,v in zip(theta,z)]
    if family == 'alternating':
        # Intersections of consecutive tangents of the unit disk.
        return [v/cos(pi*(1+eps*(-1)**i)/k) for i,v in enumerate(z)]
    raise ValueError(family)

print("mpmath digits",mp.dps)
print("scaled regular cubic coefficient, limit",fmt(cubic))
previous = mp.inf
for k in (32,128,512,2048):
    val = k**3*(regular(k)-kappa-kappa*pi**2/(12*k**2))
    grid(k,regular(k),val)
    print(k,fmt(val))
    assert abs(val-cubic)<previous
    previous = abs(val-cubic)
assert previous < mp.mpf('.002')

# For mode 2, the multiplier of H equals sin(pi*t)^2.
lam2 = mp.quad(lambda t: sin(pi*t)**5/(2*ln2*t*(1-t)), [0,mp.mpf('.5')])
print("Q eigenvalue at frequency 2",fmt(lam2))
print("k family epsilon  k^2 gap/(A+B)  gap/leading prediction")
for k in (16,32,64,128):
    reg = regular(k)
    val, loss, _, _ = measure(vertices(k,'regular',0), k,'regular')
    assert abs(val-reg)<mp.mpf('1e-53') and loss < mp.mpf('1e-100')
    val, loss, _, _ = measure(vertices(k-1,'regular',0), k,'padded')
    assert abs(val-regular(k-1))<mp.mpf('1e-53')
    gap = k*k*(val-reg)
    print(k,'padded',0,fmt(gap/loss),fmt(gap/(a*pi**2*loss/3)))
    assert gap>0
    for family in ('alternating','mode2','one'):
        for eps in map(mp.mpf,('.04','1e-14')):
            val,loss,beta2,b2 = measure(vertices(k,family,eps),k,family,eps)
            gap = k*k*(val-reg)
            # q at low frequency has coefficient lam2. A localized tangential
            # displacement has a vanishing relative continuous-kernel term.
            pred = a*pi**2*beta2 + (lam2 if family=='mode2' else a)*b2
            assert gap>0 and loss>0 and pred>0
            print(k,family,fmt(eps),fmt(gap/loss),fmt(gap/pred))
            if k==128:
                assert abs(gap/pred-1)<mp.mpf('.08')
dstar = 4*lam2/5
print("sharp normal-law coefficient",fmt(dstar))
def quartic_integrand(t):
    z = sin(pi*t)**2
    return sin(pi*t)*z**2*(9-12*z+z*z)/(64*ln2*t*(1-t))
quartic = mp.quad(quartic_integrand,[0,mp.mpf('.5')])
print("fourth-order coefficient for fixed smooth perturbation",fmt(quartic))
assert quartic < 0

def tangent_polygon(k,delta):
    step = 2*pi/k
    def support(theta):
        return 1-delta*cos(2*theta)/2
    out=[]
    for i in range(k):
        theta = i*step
        r = support(theta)
        z = (support(theta+step)-r*cos(step))/sin(step)
        out.append(exp(1j*theta)*(r+1j*z))
    return out

print("fixed delta = 1/4, k, ratio, difference from sharp disk coefficient")
for k in (32,64,128,256):
    val, loss, beta2, _ = measure(tangent_polygon(k,mp.mpf('.25')),k,'tangent',mp.mpf('.25'))
    assert beta2 < mp.mpf('1e-100')
    ratio = k*k*(val-regular(k))/loss
    print(k,fmt(ratio),fmt(ratio-dstar))
    assert 0 < ratio < dstar
print("segment limit",fmt((pi-kappa)/(pi**2/4-1)))
print("k, lower and upper bounds on optimized ratio in segment example")
for k in (32,64,128):
    r = pi/(k*sin(pi/k))
    theta = [pi*(2*i+1)/k for i in range(k)]
    points = [r*exp(1j*t)/k+1j*(k-1)*pi*mp.sign(sin(t))/(2*k) for t in theta]
    val, loss, beta2, _ = measure(points,k,'segment',mp.mpf(1)/k)
    assert beta2 < mp.mpf('1e-100')
    assert abs(loss-(k-1)**2*(pi**2/4-r**2)) < mp.mpf('1e-52')
    lower = k*k*(val-regular(k))/loss
    upper = k*k*(pi-regular(k))/loss
    assert 0<lower<=upper<dstar
    print(k,fmt(lower),fmt(upper))
for name,value in [('kappa',kappa),('cubic',cubic),('lambda_2',lam2),
                   ('d_star',dstar),('quartic',quartic),('segment_limit',(pi-kappa)/(pi**2/4-1))]:
    constant(name,value)

# Match each published table row to the LaTeX source without rounding to binary floats.
table = export("table","k missing_vertex second_harmonic fixed_deformation")
tex = Path(__file__).with_name("regular_polygons.tex").read_text(encoding="utf-8")
for k in (32,64,128):
    numbers = [values[f"padded-{k}"], values[f"mode2-{k}-"+mp.nstr(mp.mpf("1e-14"),5)],
               values[f"tangent-{k}-0.25"]]
    cells = ["%d.%06d" % divmod(int(mp.nint(x*10**6)),10**6) for x in numbers]
    table(k,*cells)
    assert ' & '.join([str(k),*cells]) in " ".join(tex.split()), cells
assert len(values) == 39
for file in outputs.values():
    file.close()
print("Finite checks passed")
