"""Render the December 5 research note from the repo root on macOS with ReportLab."""

from pathlib import Path
import re
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import Paragraph
from reportlab.lib.styles import ParagraphStyle
font='/System/Library/Fonts/Supplemental/'
for name,file in [('A','Arial'),('AB','Arial Bold'),('G','Georgia')]:
 pdfmetrics.registerFont(TTFont(name,font+file+'.ttf'))
pdfmetrics.registerFontFamily('A',normal='A',bold='AB')
source=Path('docs/benchmarks/research-note-2026-12-05.md')
body=source.read_text()
for link in re.findall(r'\]\(([^)]+)\)',body):assert (source.parent/link).is_file(),link
parts=body.strip().split('\n\n')
W,H=612,840
c=Canvas('output/pdf/quantsim-research-note.pdf',pagesize=(W,H))
c.setTitle(parts[0][2:]);c.setAuthor('Quantsim')
ink='#182F38';teal='#086968';muted='#41555D';line='#C5D4D1';tint='#EBF4F1'
def box(x,top,w,h,col):
 c.setFillColor(HexColor(col));c.rect(x,H-top-h,w,h,fill=1,stroke=0)
def label(x,y,s,col=teal,size=9,face='AB'):
 c.setFillColor(HexColor(col));c.setFont(face,size);c.drawString(x,H-y,s)
def para(s,x,y,w,sz=11,lead=15,col=ink,face='A',draw=True):
 s=re.sub(r'\[([^]]+)\]\([^)]+\)',r'\1',s)
 s=re.sub(r'\*\*(.+?)\*\*',r'<b>\1</b>',s)
 obj=Paragraph(s,ParagraphStyle('note',fontName=face,fontSize=sz,leading=lead,textColor=HexColor(col),splitLongWords=False))
 _,h=obj.wrap(w,1000)
 if draw:obj.drawOn(c,x,H-y-h)
 return h
def page(n,title):
 box(0,0,W,H,'#FCFCF8')
 label(36,36,'QUANTSIM   /   RESEARCH NOTES')
 label(479,36,'05 DECEMBER 2026',muted)
 box(36,46,540,1,teal)
 label(36,87,title,ink,27,'G')
 box(36,795,540,.6,line)
 label(36,815,'QUANTSIM    /    SELECTED DEVELOPMENT BENCHMARKS',muted,8)
 label(539,815,f'0{n} / 02',muted,8)
page(1,parts[0][2:])
y=105+para(parts[2],36,105,536,12,16)+18
rows=[r.strip('| ').split(' | ') for r in parts[3].splitlines()]
cols=[(44,115),(174,151),(340,227)]
box(36,y,540,26,ink)
for (x,w),s in zip(cols,rows[0]):label(x,y+17,s,'#FFFFFF',10)
y+=26
for i,row in enumerate(rows[2:]):
 args=[(s,x,y+8,w,10.5,13.4,teal if j==0 else ink,'AB' if j==0 else 'A') for j,((x,w),s) in enumerate(zip(cols,row))]
 h=max(para(*a,draw=False) for a in args)+16
 if i%2==0:box(36,y,540,h,tint)
 for a in args:para(*a)
 y+=h
 box(36,y,540,.45,line)
y+=12
end=y+para(parts[4],36,y,540,10,13.5,muted)
print('p1 end',end)
assert end<790
c.showPage()
page(2,parts[5][3:])
y=115
for i,part in enumerate(parts[6:11]):
 title,txt=part[2:].split('** ',1)
 x=75
 h1=para(title,x,y,490,14,18,ink,'AB',False)
 h2=para(txt,x,y,482,11.2,15,ink,draw=False)
 if i==4:box(36,y-9,540,h1+h2+24,tint)
 label(45,y+13,'0'+str(i+1),teal,10)
 para(title,x,y,490,14,18,teal,'AB')
 para(txt,x,y+h1+5,482,11.2,15)
 y+=h1+h2+26
 if i<3:box(x,y-11,490,.5,line)
print('p2 end',y)
assert y<746
para('The editable companion links each result to the original Quantsim benchmark records. This note draws on several development builds and compares methods within Quantsim.',36,750,535,10,13,muted)
c.showPage();c.save()
