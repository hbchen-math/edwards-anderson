from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
c=canvas.Canvas('wall.pdf', pagesize=(450,176))
c.setTitle("Staggered openings with a five-step crossing")
slate='#26394A'; line='#9DAFBC'; color='#006E76'; accent='#BB4B24'
def seg(x1,y1,x2,y2,col,width):
 c.setStrokeColor(HexColor(col)); c.setLineWidth(width); c.line(x1,y1,x2,y2)
def dot(x,y,col,r):
 c.setFillColor(HexColor(col)); c.circle(x,y,r,stroke=0,fill=1)
def words(x,y,s,col=slate,size=9,b=False):
 c.setFillColor(HexColor(col)); c.setFont('Helvetica-Bold' if b else 'Helvetica',size); c.drawString(x,y,s)
def loc(i,j):return (10+15*i,12+15*j)
c.setLineCap(1)
c.setFillColor(HexColor('#DEEFED')); c.roundRect(108,5,29,165,4,fill=1,stroke=0)
for i in range(16):
 for j in range(11):
  if j<10: seg(*loc(i,j),*loc(i,j+1),color if i in (7,8) else line,1.25 if i in (7,8) else .62)
  if i<15:
   if i==6 and j not in (0,10) or i==8 and j!=5:
    x,y=loc(i,j); seg(x+6,y,x+9,y,'#D8B6A6',.75)
   else: seg(*loc(i,j),*loc(i+1,j),color if i==7 else line,.95 if i==7 else .62)
for i in range(16):
 for j in range(11):dot(*loc(i,j),color if i in (7,8) else slate,1.28 if i in (7,8) else 1.0)
for i,j in ((6,0),(6,10),(8,5)):
 seg(*loc(i,j),*loc(i+1,j),accent,2.6)
 for k in (0,1):dot(*loc(i+k,j),accent,2.25)
for t,u in [((4,10),(7,10)),((7,10),(7,7)),((7,7),(8,7)),((8,7),(8,5)),((8,5),(11,5))]:
 seg(*loc(*t),*loc(*u),accent,2)
words(262,151,'One wall, two columns',slate,11,True)
words(262,130,'Left openings occur at rows 0 and 10.')
words(262,117,'The right opening is at row 5.')
words(262,94,'Every crossing travels at least five')
words(262,81,'vertical steps inside the wall.')
for i,(co,l) in enumerate([(accent,'A crossing and the openings'),(color,'The two-column ladder'),('#D8B6A6','Deleted bond position')]):
 y=55-16*i; seg(263,y,276,y,co,1.8);words(283,y-3,l,slate,8.6)
c.showPage();c.save()
