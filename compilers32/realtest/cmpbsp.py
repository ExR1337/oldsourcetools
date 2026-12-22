import struct,sys
# compare two BSPs lump by lump
a,b=[open(p,'rb').read() for p in sys.argv[1:3]]
names={8:'lighting',53:'lighting HDR',55:'leaf ambient LDR',56:'leaf ambient',40:'pakfile (prop lighting)',15:'world lights',54:'world lights HDR',7:'faces',35:'game',51:'ambient idx',52:'ambient idx',46:'vert normals',0:'entities',33:'disp verts',34:'disp lm alpha'}
bad=0
for i in range(64):
    x=struct.unpack_from('<4i',a,8+16*i); y=struct.unpack_from('<4i',b,8+16*i)
    p,q=a[x[0]:x[0]+x[1]],b[y[0]:y[0]+y[1]]
    if p==q: continue
    bad+=1; n=sum(1 for u,v in zip(p,q) if u!=v); m=max((abs(u-v) for u,v in zip(p,q)),default=0)
    print(f'  lump {i} {names.get(i,"")}: {len(p)}/{len(q)} bytes, {n} differ, by at most {m}')
print('IDENTICAL' if a==b else 'same lumps' if not bad else f'{bad} lumps differ')
