#!/usr/bin/env python3
"""tools/make_banners.py - regenerate the decorative SVGs in images/ (bulk hero, page banners, navbar mark).

In plain words: the images are drawn from code with fixed random seeds in the
site palette, so they can be re-coloured or resized here instead of by hand.
Usage: python3 tools/make_banners.py images
"""
import math, random, sys, os
out = sys.argv[1]
P = ["#1b6e63","#2a9d8f","#e9c46a","#f4a261","#e76f51","#8ab17d","#5e60ce","#48cae4","#c77dff","#4ea8de"]
BG = '<defs><linearGradient id="bg" x1="0" y1="0" x2="1" y2="1"><stop offset="0" stop-color="#fbfdfd"/><stop offset="1" stop-color="#e6f2ef"/></linearGradient></defs>'
def w(name, s): open(os.path.join(out, name), "w").write(s)
def r(x): return f"{x:.1f}"

def smooth_track(rng, n, base, peaks):
    ys=[]
    for i in range(n):
        y=base
        for (c,h,wd) in peaks: y+=h*math.exp(-((i-c)/wd)**2)
        ys.append(y)
    return ys

def coverage(x0, x1, ybase, ys, scale, color, op):
    n=len(ys); pts=[(x0+(x1-x0)*i/(n-1), ybase-ys[i]*scale) for i in range(n)]
    d="M"+r(x0)+","+r(ybase)+" "+" ".join("L"+r(x)+","+r(y) for x,y in pts)+" L"+r(x1)+","+r(ybase)+" Z"
    line="M"+" L".join(r(x)+","+r(y) for x,y in pts)
    return f'<path d="{d}" fill="{color}" opacity="{op}"/><path d="{line}" fill="none" stroke="{color}" stroke-width="1.6" opacity="0.9"/>'

# ---- bulk hero: a bulk RNA-seq result: clustered heatmap of DE genes x samples,
# sample PCA, and an MA plot (original drawing on simulated numbers, two conditions x 4 replicates)
def hero_bulk():
    rng=random.Random(11); W,H=1200,440
    LOW,MID,HIGH=(42,157,143),(248,246,236),(231,111,81)
    def mix(a,b,t): return "#%02x%02x%02x"%tuple(int(a[k]+(b[k]-a[k])*t) for k in range(3))
    def col(z):
        z=max(-2.2,min(2.2,z))/2.2
        return mix(MID,HIGH,z) if z>=0 else mix(MID,LOW,-z)
    T='font-family="Helvetica, Arial, sans-serif" fill="#3f5f5a"'
    s=[f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" role="img" aria-label="A bulk RNA-seq result: a clustered heatmap of differentially expressed genes across control and treatment samples, a sample PCA, and an MA plot">',BG,f'<rect width="{W}" height="{H}" rx="18" fill="url(#bg)"/>']
    # heatmap: 8 samples (4 control, 4 treatment) x 28 genes (14 up, 14 down in treatment)
    hx,hy,cw,ch=150,92,44,10.5; ns,ng=8,28
    s.append(f'<rect x="{hx-110}" y="30" width="{ns*cw+140}" height="{H-60}" rx="14" fill="#ffffff" opacity="0.55"/>')
    for c in range(ns):
        s.append(f'<rect x="{hx+c*cw+1}" y="{hy-16}" width="{cw-2}" height="10" rx="2" fill="{"#2a9d8f" if c<4 else "#e76f51"}"/>')
    for g in range(ng):
        up=g<ng//2; eff=rng.uniform(0.9,1.7)*(1 if up else -1)
        for c in range(ns):
            z=(eff if c>=4 else -eff)+rng.gauss(0,0.45)
            s.append(f'<rect x="{hx+c*cw}" y="{r(hy+g*ch)}" width="{cw}" height="{ch}" fill="{col(z)}"/>')
    # column dendrogram: pairs, then quads, then the condition split
    top=hy-22
    def ubar(x1,x2,y,h): return f'<path d="M{r(x1)},{r(y)} V{r(y-h)} H{r(x2)} V{r(y)}" fill="none" stroke="#5f7f7a" stroke-width="1.4"/>'
    cx=[hx+c*cw+cw/2 for c in range(ns)]
    pairs=[(cx[2*k]+cx[2*k+1])/2 for k in range(4)]
    for k in range(4): s.append(ubar(cx[2*k],cx[2*k+1],top,8))
    quads=[(pairs[0]+pairs[1])/2,(pairs[2]+pairs[3])/2]
    s.append(ubar(pairs[0],pairs[1],top-8,7)); s.append(ubar(pairs[2],pairs[3],top-8,7))
    s.append(ubar(quads[0],quads[1],top-15,16))
    # row dendrogram: two clades (up, down), each split again
    lx=hx-8
    def lbar(y1,y2,x,w): return f'<path d="M{r(x)},{r(y1)} H{r(x-w)} V{r(y2)} H{r(x)}" fill="none" stroke="#5f7f7a" stroke-width="1.4"/>'
    rows=[hy+g*ch+ch/2 for g in range(ng)]
    q=ng//4; mids=[]
    for k in range(4):
        a,b=rows[k*q],rows[(k+1)*q-1]; s.append(lbar(a,b,lx,10)); mids.append((a+b)/2)
    s.append(lbar(mids[0],mids[1],lx-10,12)); s.append(lbar(mids[2],mids[3],lx-10,12))
    s.append(lbar((mids[0]+mids[1])/2,(mids[2]+mids[3])/2,lx-22,22))
    yl=hy+ng*ch+24
    s.append(f'<text x="{r(hx+2*cw)}" y="{r(yl)}" font-size="15" text-anchor="middle" {T}>control</text>')
    s.append(f'<text x="{r(hx+6*cw)}" y="{r(yl)}" font-size="15" text-anchor="middle" {T}>treatment</text>')
    # colour key
    for k in range(40):
        s.append(f'<rect x="{r(hx+2*cw-60+k*3)}" y="{r(yl+14)}" width="3.2" height="8" fill="{col(-2.2+4.4*k/39)}"/>')
    s.append(f'<text x="{r(hx+2*cw+70)}" y="{r(yl+22)}" font-size="12" {T}>z-score</text>')
    # PCA panel
    px,py,pw,ph=590,60,270,300
    s.append(f'<rect x="{px-20}" y="30" width="{pw+40}" height="{H-60}" rx="14" fill="#ffffff" opacity="0.55"/>')
    s.append(f'<line x1="{px}" y1="{py+ph}" x2="{px+pw}" y2="{py+ph}" stroke="#7f9995"/><line x1="{px}" y1="{py}" x2="{px}" y2="{py+ph}" stroke="#7f9995"/>')
    for (gx,gy,c) in [(px+70,py+120,"#2a9d8f"),(px+200,py+190,"#e76f51")]:
        s.append(f'<ellipse cx="{gx}" cy="{gy}" rx="52" ry="40" fill="{c}" opacity="0.12" stroke="{c}" stroke-opacity="0.5"/>')
        for k in range(4):
            s.append(f'<circle cx="{r(gx+rng.gauss(0,16))}" cy="{r(gy+rng.gauss(0,13))}" r="7.5" fill="{c}" stroke="#ffffff" stroke-width="1.5"/>')
    s.append(f'<text x="{px+pw/2}" y="{py+ph+26}" font-size="14" text-anchor="middle" {T}>PC1 (64%)</text>')
    s.append(f'<text x="{px-8}" y="{py+ph/2}" font-size="14" text-anchor="middle" transform="rotate(-90 {px-8} {py+ph/2})" {T}>PC2 (12%)</text>')
    # MA plot
    mx,my,mw,mh=920,60,250,300
    s.append(f'<rect x="{mx-20}" y="30" width="{mw+40}" height="{H-60}" rx="14" fill="#ffffff" opacity="0.55"/>')
    zy=my+mh/2
    for i in range(1100):
        a=rng.random()**0.7; x=mx+8+a*(mw-16)
        spread=(1-a)*2.2+0.35; lfc=rng.gauss(0,spread*0.45)
        sig=False
        if rng.random()<0.07 and a>0.15:
            lfc=math.copysign(rng.uniform(1.1,2.6),rng.random()-0.45); sig=True
        y=zy-lfc*48
        if not (my+4<y<my+mh-4): continue
        c=("#e76f51" if lfc>0 else "#2a9d8f") if sig else "#9aa9a6"
        s.append(f'<circle cx="{r(x)}" cy="{r(y)}" r="{2.7 if sig else 1.9}" fill="{c}" opacity="{0.85 if sig else 0.4}"/>')
    s.append(f'<line x1="{mx}" y1="{r(zy)}" x2="{mx+mw}" y2="{r(zy)}" stroke="#3f5f5a" stroke-width="1.2" stroke-dasharray="5 4"/>')
    s.append(f'<line x1="{mx}" y1="{my+mh}" x2="{mx+mw}" y2="{my+mh}" stroke="#7f9995"/><line x1="{mx}" y1="{my}" x2="{mx}" y2="{my+mh}" stroke="#7f9995"/>')
    s.append(f'<text x="{mx+mw/2}" y="{my+mh+26}" font-size="14" text-anchor="middle" {T}>mean expression</text>')
    s.append(f'<text x="{mx-8}" y="{my+mh/2}" font-size="14" text-anchor="middle" transform="rotate(-90 {mx-8} {my+mh/2})" {T}>log2 fold change</text>')
    s.append('</svg>'); w("hero_bulk.svg","\n".join(s))

def banner(name, label, body):
    W,H=1200,140
    s=[f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" role="img" aria-label="{label}">',BG,f'<rect width="{W}" height="{H}" rx="14" fill="url(#bg)"/>']+body+['</svg>']
    w(name,"\n".join(s))

def steps_banner():   # a chain of steps: nodes joined by arrows, two parallel tracks merging
    rng=random.Random(3); b=[]
    ys=[45,95]; xs=[60+i*100 for i in range(11)]
    for t,y in enumerate(ys):
        for i,x in enumerate(xs):
            if i: b.append(f'<line x1="{xs[i-1]+16}" y1="{y}" x2="{x-18}" y2="{y}" stroke="#1b6e63" stroke-width="2" opacity="0.35"/><path d="M{x-24},{y-5} l7,5 l-7,5" fill="none" stroke="#1b6e63" stroke-width="2" opacity="0.45"/>')
            col=P[(i+t*3)%len(P)]
            b.append(f'<circle cx="{x}" cy="{y}" r="14" fill="{col}" opacity="0.8"/><circle cx="{x}" cy="{y}" r="5" fill="#ffffff" opacity="0.85"/>')
    b.append(f'<path d="M{xs[-1]+16},{ys[0]} C1180,{ys[0]} 1150,70 1185,70 M{xs[-1]+16},{ys[1]} C1180,{ys[1]} 1150,70 1185,70" fill="none" stroke="#1b6e63" stroke-width="2" opacity="0.35"/>')
    return b

def learn_banner():   # clusters of cells, a soft embedding
    rng=random.Random(11); b=[]
    cents=[(80+i*104+rng.uniform(-15,15), rng.uniform(40,100)) for i in range(11)]
    for k,(cx,cy) in enumerate(cents):
        col=P[k%len(P)]
        for j in range(55):
            a=rng.uniform(0,6.283); rr=abs(rng.gauss(0,1))*16
            b.append(f'<circle cx="{r(cx+math.cos(a)*rr*1.6)}" cy="{r(cy+math.sin(a)*rr)}" r="2.4" fill="{col}" opacity="0.6"/>')
    return b

def ref_banner():     # a heatmap: genes by cell types
    rng=random.Random(5); b=[]
    cols=["#e6f2ef","#bfe0d9","#8ccabd","#4fa898","#2a9d8f","#1b6e63"]
    for i in range(48):
        for j in range(5):
            v=rng.random()*0.45
            if (i//10)==j: v=0.55+rng.random()*0.45
            c=cols[min(5,int(v*6))]
            b.append(f'<rect x="{40+i*23.5:.1f}" y="{18+j*21}" width="21" height="19" rx="3" fill="{c}"/>')
    return b

def bulk_banner():    # coverage tracks
    rng=random.Random(2); b=[]
    n=300
    for k,col in enumerate(["#1b6e63","#e76f51","#5e60ce"]):
        pk=[(rng.uniform(0,n),rng.uniform(15,34),rng.uniform(3,9)) for _ in range(14)]
        ys=smooth_track(rng,n,1,pk); m=max(ys); ys=[y*30/m for y in ys]
        b.append(coverage(30,1170,48+k*40,ys,1.0,col,0.3))
    return b

def mark():   # navbar logo and favicon: a cell (membrane, nucleus) over a peak
    s='''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 64 64" width="64" height="64" role="img" aria-label="Cresko Lab analysis">
<circle cx="32" cy="32" r="30" fill="#1b6e63"/>
<circle cx="32" cy="27" r="15" fill="none" stroke="#ffffff" stroke-width="3"/>
<circle cx="35" cy="24" r="5.5" fill="#e9c46a"/>
<path d="M8,50 C18,50 20,49 24,47 C27,45 28,34 32,34 C36,34 37,45 40,47 C44,49 46,50 56,50" fill="none" stroke="#ffffff" stroke-width="3" stroke-linecap="round"/>
</svg>'''
    w("mark.svg",s)

hero_bulk()
banner("banner_steps.svg","A chain of pipeline steps",steps_banner())
banner("banner_learn.svg","Clusters of cells in an embedding",learn_banner())
banner("banner_reference.svg","A heatmap of genes by cell type",ref_banner())
banner("banner_bulk.svg","Read coverage tracks of three samples",bulk_banner())
mark()
