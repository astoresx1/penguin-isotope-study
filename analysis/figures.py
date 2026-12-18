"""Draw data figures with Pillow. Point estimates and intervals are read from the CSV results.
Optionally set PENGUIN_FONT to a path for a local Simplified Chinese TrueType font.
"""
from PIL import Image,ImageDraw,ImageFont
from pathlib import Path
import csv,os
from functools import lru_cache
root=Path(__file__).resolve().parent
def data(s):
    with (root/'results'/(s+'.csv')).open(encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))
rows={(z['test'],z['iso']):z for z in data('estimates')}
g=data('gentoo_days')
def findfile(paths):
    for p in paths:
        if p and Path(p).is_file(): return str(p)
    raise RuntimeError('Set PENGUIN_FONT to a CJK TrueType font before drawing figures.')
cn=findfile([os.getenv('PENGUIN_FONT'),'C:/Windows/Fonts/msyh.ttc','/System/Library/Fonts/PingFang.ttc','/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc'])
latin=findfile(['C:/Windows/Fonts/arial.ttf','/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf',cn])
bold=findfile(['C:/Windows/Fonts/arialbd.ttf','/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf',cn])
S=5
@lru_cache(None)
def F(size,face):
    return ImageFont.truetype(face,round(size*S))
ink='#14282F'; gray='#405661'; line='#A8B6BA';lt='#DCE3E5'
navy='#155876';gold='#A2461D'
def label(x,y,s,size=9,face=cn,c=ink,anchor='mm'):
    draw.text((round(S*x),round(S*y)),str(s),font=F(size,face),fill=c,anchor=anchor)
def rule(x,y,x2,y2,c=line,w=.6):
    draw.line((round(x*S),round(y*S),round(x2*S),round(y2*S)),fill=c,width=round(w*S))
def dot(x,y,r,c,shape=0):
    bb=((x-r)*S,(y-r)*S,(x+r)*S,(y+r)*S)
    if shape==0:draw.ellipse(bb,fill=c)
    elif shape==1:draw.rectangle(bb,fill=c)
    else:draw.polygon([(x*S,(y-r*1.2)*S),((x+r*1.2)*S,y*S),(x*S,(y+r*1.2)*S),((x-r*1.2)*S,y*S)],fill=c)
def fmt(v):return ('%.2f'%v).replace('-','−') if v!=0 else '0'
W=464
im=Image.new('RGB',(S*W,161*S),'white')
draw=ImageDraw.Draw(im)
for j,(test,name) in enumerate([('main','三种合并'),('Adelie','阿德利企鹅'),('Chinstrap','帽带企鹅'),('Gentoo','巴布亚企鹅')]):
    y=36+j*24
    label(3,y,name,9.1,cn,ink,'lm')
    label(78,y,rows[test,'N']['n'],9,latin,gray,'rm')
label(77,11,'n',9,bold,gray,'rm')
rule(2,48,458,48,line)
for idx, (k,iso,color) in enumerate([('N','δ¹⁵N',navy),('C','δ¹³C',gold)]):
    x0=95+idx*190
    x1=x0+168
    def X(v):return x0+(v+.10)/.24*168
    label(x0+3,10,'AB'[idx],10,bold,ink)
    label((x0+x1)/2,10,iso,11,bold,color)
    for t in [-.10,-.05,0,.05,.10]:
        x=X(t)
        rule(x,21,x,123,gray if t==0 else lt,1 if t==0 else .52)
        label(x,132,fmt(t),8.1,latin,ink)
    rule(x0,123,x1,123,gray,.65)
    for j,test in enumerate(['main','Adelie','Chinstrap','Gentoo']):
        z=rows[test,k];y=36+j*24
        a,u,b=[X(float(z[col])) for col in ['low','delta','high']]
        rule(a,y,b,y,color,1.35)
        rule(a,y-3,a,y+3,color,1)
        rule(b,y-3,b,y+3,color,1)
        dot(u,y,3.2,color,2 if j==0 else idx)
label(274,151,'异巢与同巢平均绝对差之差  Δ（‰）',9)
im.save(root/'fig1.png',dpi=(360,360))
im=Image.new('RGB',(S*W,184*S),'white')
draw=ImageDraw.Draw(im)
# Time is categorical. Daily contrasts are equally spaced within season.
xx=[43+i*28+([0,15,30][0 if i<3 else 1 if i<9 else 2]) for i in range(14)]
def Y(t):return 18+(.4-t)*175
for v in [.4,.3,.2,.1,0,-.1,-.2]:
    y=Y(v)
    label(24,y,'0' if not v else ('%.1f'%v).replace('-','−'),8.3,latin,ink,'rm')
    rule(30,y,461,y,gray if v==0 else lt,.95 if v==0 else .5)
for i in [3,9]:
    x=(xx[i-1]+xx[i])/2
    rule(x,15,x,180,line,.7)
label(3,6,'Δ (‰)',9,latin,ink,'lm')
label(23,138,'月/日',8,cn,gray,'rm')
label(22,152,'n',9,bold,gray,'rm')
for i,z in enumerate(g):
    x=xx[i]; y=Y(float(z['N_delta']))
    rule(x,Y(0),x,y,navy,1.3)
    dot(x,y,3.1,navy)
    label(x,138,z['day'][5:].replace('-','/'),7.8,latin,ink)
    label(x,152,z['n'],8.6,latin,gray)
for a,b,z in zip([0,3,9],[2,8,13],data('gentoo_seasons')):
    l=xx[a]-11;r=xx[b]+11;y=Y(float(z['N_delta']))
    for x in range(l,r,6):
        rule(x,y,min(x+3.5,r),y,gold,1.15)
    label((l+r)/2,172,'20'+z['season'][3:5]+'/'+z['season'][5:],9.5,bold,ink)
    label((l+r)/2,6,'Δ = %.3f'%float(z['N_delta']),9,bold,gold)
im.save(root/'fig2.png',dpi=(360,360))

