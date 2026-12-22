#!/usr/bin/env python3
# genmap.py OUT.vmf [BLOCKS]: a sealed test map: streets, hollow buildings with doors and windows,
# displacement ground, sun, lamps and props. The same every time.
import sys,random,math
out=sys.argv[1]; NB=int(sys.argv[2]) if len(sys.argv)>2 else 4
R=random.Random(7); nid=[1]
def ID(): nid[0]+=1; return nid[0]
B=640; ST=256; P=B+ST; H=768
S=NB*P+ST; half=S//2
def side(p,m,u,v,ls=16,disp=''):
    return '\t\tside\n\t\t{\n\t\t\t"id" "%d"\n\t\t\t"plane" "(%g %g %g) (%g %g %g) (%g %g %g)"\n\t\t\t"material" "%s"\n\t\t\t"uaxis" "[%s 0] 0.25"\n\t\t\t"vaxis" "[%s 0] 0.25"\n\t\t\t"rotation" "0"\n\t\t\t"lightmapscale" "%d"\n\t\t\t"smoothing_groups" "0"\n%s\t\t}\n'%((ID(),)+p[0]+p[1]+p[2]+(m,u,v,ls,disp))
def box(a,b,mat,top=None,disp='',ls=16,bottom=None):
    x0,y0,z0=a; x1,y1,z1=b; m=mat; t=top or m; bt=bottom or m
    s='\tsolid\n\t{\n\t\t"id" "%d"\n'%ID()
    s+=side(((x0,y1,z1),(x1,y1,z1),(x1,y0,z1)),t,'1 0 0','0 -1 0',ls,disp)
    s+=side(((x0,y0,z0),(x1,y0,z0),(x1,y1,z0)),bt,'1 0 0','0 -1 0',ls)
    s+=side(((x0,y1,z1),(x0,y0,z1),(x0,y0,z0)),m,'0 1 0','0 0 -1',ls)
    s+=side(((x1,y1,z0),(x1,y0,z0),(x1,y0,z1)),m,'0 1 0','0 0 -1',ls)
    s+=side(((x1,y1,z1),(x0,y1,z1),(x0,y1,z0)),m,'1 0 0','0 0 -1',ls)
    s+=side(((x1,y0,z0),(x0,y0,z0),(x0,y0,z1)),m,'1 0 0','0 0 -1',ls)
    return s+'\t}\n'
ND='tools/toolsnodraw'; SK='tools/toolsskybox'
W=[]; D=[]; E=[]
# shell
T=32
W.append(box((-half-T,-half-T,-64),(half+T,half+T,-32),ND))
W.append(box((-half-T,-half-T,H),(half+T,half+T,H+T),SK))
for a,b in (((-half-T,-half-T,-32),(-half,half+T,H)),((half,-half-T,-32),(half+T,half+T,H)),((-half,-half-T,-32),(half,-half,H)),((-half,half,-32),(half,half+T,H))): W.append(box(a,b,SK))
def height(x,y): return 10*math.sin(x/170.0)*math.cos(y/230.0)+6
def disp(x0,y0,n):
    p=3; k=(1<<p)+1; s='\t\t\tdispinfo\n\t\t\t{\n\t\t\t\t"power" "3"\n\t\t\t\t"startposition" "[%g %g 0]"\n\t\t\t\t"elevation" "0"\n\t\t\t\t"subdiv" "0"\n'%(x0,y0)
    rows=[[height(x0+i*n/(k-1),y0+j*n/(k-1)) for i in range(k)] for j in range(k)]
    def block(nm,f): return '\t\t\t\t%s\n\t\t\t\t{\n'%nm+''.join('\t\t\t\t\t"row%d" "%s"\n'%(j,' '.join(f(j,i) for i in range(k))) for j in range(k))+'\t\t\t\t}\n'
    s+=block('normals',lambda j,i:'0 0 1' if rows[j][i]>=0 else '0 0 -1')
    s+=block('distances',lambda j,i:'%g'%abs(round(rows[j][i],3)))
    s+=block('offsets',lambda j,i:'0 0 0')
    s+=block('offset_normals',lambda j,i:'0 0 1')
    s+=block('alphas',lambda j,i:'%d'%((i*31+j*17)%256))
    s+='\t\t\t\ttriangle_tags\n\t\t\t\t{\n'+''.join('\t\t\t\t\t"row%d" "%s"\n'%(j,' '.join(['9']*(2*(k-1)))) for j in range(k-1))+'\t\t\t\t}\n\t\t\t\tallowed_verts\n\t\t\t\t{\n\t\t\t\t\t"10" "-1 -1 -1 -1 -1 -1 -1 -1 -1 -1"\n\t\t\t\t}\n\t\t\t}\n'
    return s
# ground: displacements in the streets' grid, over a flat slab that seals
W.append(box((-half,-half,-32),(half,half,-16),'t/ground'))
n=256; k=0
y=-half
while y<half:
    x=-half
    while x<half:
        nx,ny=min(n,half-x),min(n,half-y)
        if nx==n and ny==n: W.append(box((x,y,-16),(x+n,y+n,0),ND,'t/blend',disp(x,y,n)))
        else: W.append(box((x,y,-16),(x+nx,y+ny,0),'t/ground'))
        x+=n
    y+=n
mats=['t/brick','t/plaster','t/concrete','t/wood']
def ent(c,**kv): E.append('entity\n{\n\t"id" "%d"\n\t"classname" "%s"\n'%(ID(),c)+''.join('\t"%s" "%s"\n'%(a,b) for a,b in kv.items())+'}\n')
def detail(b): D.append('entity\n{\n\t"id" "%d"\n\t"classname" "func_detail"\n%s}\n'%(ID(),b))
for by in range(NB):
    for bx in range(NB):
        x0=-half+ST+bx*P; y0=-half+ST+by*P; x1=x0+B; y1=y0+B
        m=mats[(bx*3+by)%4]; h=R.choice([256,320,384]); w=16
        # four walls with a door and two windows each, a roof, an inner wall with a door
        def wall(ax,c0,c1,a0,a1):
            # along axis ax from a0 to a1, thickness c0..c1
            L=a1-a0; dm=a0+L//2+R.choice([-96,0,96])
            wn=[a0+96,a1-96-64]
            cuts=[(dm-32,dm+32,16,128)]+[(q,q+64,64,128) for q in wn if abs(q+32-dm)>80]
            cuts.sort(); cur=a0
            def b(u0,u1,z0,z1):
                if u1<=u0 or z1<=z0: return
                W.append(box((u0,c0,z0),(u1,c1,z1),m) if ax==0 else box((c0,u0,z0),(c1,u1,z1),m))
            for (q0,q1,z0,z1) in cuts:
                b(cur,q0,0,h); b(q0,q1,0,z0); b(q0,q1,z1,h); cur=q1
            b(cur,a1,0,h)
        wall(0,y0,y0+w,x0,x1); wall(0,y1-w,y1,x0,x1); wall(1,x0,x0+w,y0+w,y1-w); wall(1,x1-w,x1,y0+w,y1-w)
        W.append(box((x0,y0,h),(x1,y1,h+16),m,'t/roof'))
        ym=(y0+y1)//2+R.choice([-64,0,64])
        W.append(box((x0+w,ym,0),(x0+w+200,ym+w,h),'t/plaster')); W.append(box((x0+w+264,ym,0),(x1-w,ym+w,h),'t/plaster')); W.append(box((x0+w+200,ym,128),(x0+w+264,ym+w,h),'t/plaster'))
        # details: crates, beams, railings
        for i in range(10):
            cx=R.randrange(x0+40,x1-80,8); cy=R.randrange(y0+40,y1-80,8); s=R.choice([24,32,40]); detail(box((cx,cy,0),(cx+s,cy+s,s),'t/wood'))
        for i in range(6): detail(box((x0+w+i*96,y0+w,h-24),(x0+w+i*96+16,ym,h-8),'t/wood'))
        for i in range(8): detail(box((x0+i*80,y0-24,h+16),(x0+i*80+8,y0-16,h+56),'t/metal'))
        detail(box((x0,y0-24,h+52),(x1,y0-16,h+60),'t/metal'))
        ent('light',origin='%d %d %d'%((x0+x1)//2,(y0+ym)//2,h-60),_light='255 220 180 %d'%R.choice([120,200,300]),_quadratic_attn='1')
        ent('light',origin='%d %d %d'%((x0+x1)//2,(y1+ym)//2,h-60),_light='200 220 255 200',_quadratic_attn='1')
        ent('light_spot',origin='%d %d 180'%(x0-40,y0+B//2),angles='-90 0 0',pitch='-90',_inner_cone='30',_cone='50',_light='255 200 120 400',_quadratic_attn='1',_exponent='1')
np=[0]
for i in range(NB*NB*8):
    x=R.randrange(-half+48,half-48,8); y=R.randrange(-half+48,half-48,8)
    ent('prop_static',origin='%d %d 12'%(x,y),angles='0 %d 0'%R.randrange(0,360,15),model='models/props_bench/prop%s.mdl'%('02','04','08','09')[i%4],solid='6',skin='0',fademindist='-1',fadescale='1',screenspacefade='0',disableshadows='0')
ent('light_environment',origin='0 0 700',angles='-50 35 0',pitch='-50',_light='255 240 210 600',_ambient='150 180 220 200',_lightHDR='-1 -1 -1 1',_ambientHDR='-1 -1 -1 1')
ent('info_player_terrorist',origin='%d %d 32'%(-half+100,-half+100)); ent('info_player_counterterrorist',origin='%d %d 32'%(half-100,half-100))
for i in range(12): ent('env_cubemap',origin='%d %d 72'%(R.randrange(-half+48,half-48,8),-half+100+i*((S-200)//12)),cubemapsize='6')
open(out,'w').write('versioninfo\n{\n\t"editorversion" "400"\n\t"mapversion" "1"\n\t"formatversion" "100"\n}\nworld\n{\n\t"id" "1"\n\t"mapversion" "1"\n\t"classname" "worldspawn"\n\t"skyname" "sky_day01_01"\n'+''.join(W)+'}\n'+''.join(D)+''.join(E))
print(len(W),'world brushes',len(D),'detail',len(E),'entities, size',S)
