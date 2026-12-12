import sys, json; sys.path[:0]=['/tmp','.']
import try8, padcheck as PC, viz_board as V, copy
from geom import check
import layout_l8 as L
def build(a2=20, vdy=5.4, ost='L', ds='R', extraPA=None, png=None, cy=2.6):
    r=json.load(open('tune8d.json'))[0][2]
    c=dict(r); c['cy']=cy; c['a2']=a2; c['vdy']=vdy
    d3x=dict(gside='L', gres=True, gvia='out', rc_pre=1.3); c.pop('d3x'); c['D2']=tuple(c['D2'])
    pa=dict(ostub=ost, dside=ds, boss='R'); pa.update(extraPA or {})
    P,R=try8.plan(extra={'D3': d3x, 'PA': pa}, **c)
    b=try8.Board(); o4,t,end=L.column3(b,0,0,'P0_',P,R)
    bb=copy.deepcopy(b)
    for fp in bb.fps:
        for q in PC.fp_pads(fp): bb.rect(q[0],q[1],q[2],q[3],'B.Cu',q[4],'PAD')
    bad=check(bb,'B.Cu',clr=0.15,bounds=(0,0,L.D,4*L.D),edge=0.3)+check(bb,'In3.Cu',clr=0.15,bounds=(0,0,L.D,4*L.D),edge=0.3)
    if png:
        bb.vias=[v for v in bb.vias if v['kind'] not in ('probe','gnd_buried')]
        V.draw(bb,['B.Cu'],png,xlim=(-0.5,18.35),ylim=(-0.5,71.9),title='L8')
    return b,o4,end,bad,c,pa
if __name__=='__main__':
    b,o4,end,bad,c,pa=build(png='/tmp/l8n.png')
    print(end,o4['paout_via']); [print(x) for x in bad]
