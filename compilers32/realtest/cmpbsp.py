import struct,sys
# compare two BSPs lump by lump; lighting as brightness
a,b=[open(p,'rb').read() for p in sys.argv[1:3]]
names={8:'lighting',53:'lighting HDR',55:'leaf ambient LDR',56:'leaf ambient',40:'pakfile (prop lighting)',15:'world lights',54:'world lights HDR',7:'faces',35:'game',26:'displacements'}
bad=0
def col(p,k):
    r,g,bb,e=struct.unpack_from('<3Bb',p,k); m=2.0**e
    return r*m,g*m,bb*m
def shown(v): return min(255.0,255.0*(max(v,0)/255.0)**(1/2.2))
for i in range(64):
    x=struct.unpack_from('<4i',a,8+16*i); y=struct.unpack_from('<4i',b,8+16*i)
    p,q=a[x[0]:x[0]+x[1]],b[y[0]:y[0]+y[1]]
    if p==q: continue
    bad+=1; d=[k for k,(u,v) in enumerate(zip(p,q)) if u!=v]; m=max((abs(p[k]-q[k]) for k in d),default=0)
    print(f'  lump {i} {names.get(i,"")}: {len(p)}/{len(q)} bytes, {len(d)} differ, by at most {m}')
    if i in (8,53) and len(p)==len(q):
        w=[]; 
        for k in sorted({k//4*4 for k in d}):
            u,v=col(p,k),col(q,k); w.append(max(abs(shown(s)-shown(t)) for s,t in zip(u,v)))
        w.sort(); h=[sum(1 for z in w if z>t) for t in (0.5,1,2,4,8,16)]
        print(f'     {len(w)} of {len(p)//4} luxels; on screen (0-255): typical {w[len(w)//2]:.2f}, most {w[-1]:.2f}; more than 0.5/1/2/4/8/16: {h}')
    if i==26: print('     at',[(k//176,k%176,p[k],q[k]) for k in d[:8]])
print('IDENTICAL' if a==b else 'same lumps' if not bad else f'{bad} lumps differ')
