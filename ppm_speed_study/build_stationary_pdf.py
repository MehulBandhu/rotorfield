"""Build the stationary comparison PDF using the bundled reportlab runtime."""
from pathlib import Path
import json,html
from reportlab.platypus import SimpleDocTemplate,Paragraph,Table,TableStyle,Spacer
from reportlab.lib import colors
from reportlab.lib.styles import getSampleStyleSheet,ParagraphStyle
from reportlab.lib.pagesizes import A4
from pypdf import PdfReader,PdfWriter

R=Path(__file__).resolve().parent/'stationary_measurement'
data=json.loads((R/'results/report_content.json').read_text())
styles=getSampleStyleSheet()
styles['BodyText'].fontSize=10;styles['BodyText'].leading=14;styles['BodyText'].spaceAfter=9
styles['Title'].fontSize=23;styles['Title'].leading=28;styles['Title'].alignment=0
styles['Heading2'].fontSize=14;styles['Heading2'].leading=18;styles['Heading2'].textColor=colors.HexColor('#19747e')
styles.add(ParagraphStyle(name='Cell',fontName='Helvetica',fontSize=8.2,leading=11))
flow=[]
for item in data:
    kind=item['kind']
    if kind=='table':
        rows=[item['headers']]+item['rows']
        content=[[Paragraph(html.escape(str(x)),styles['Cell']) for x in row] for row in rows]
        widths=[145]+[(A4[0]-88-145)/4]*4
        table=Table(content,colWidths=widths,hAlign='LEFT',repeatRows=1)
        table.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#dceef0')),('ROWBACKGROUNDS',(0,1),(-1,-1),[colors.white,colors.HexColor('#f4f7f8')]),
           ('VALIGN',(0,0),(-1,-1),'TOP'),('TOPPADDING',(0,0),(-1,-1),8),('BOTTOMPADDING',(0,0),(-1,-1),8)]))
        flow.extend([table,Spacer(1,10)])
    else:
        # Reportlab's base Helvetica uses ASCII hyphens for reliable rendering.
        text=item['text'].replace('—','-').replace('–','-').replace('’',"'")
        flow.append(Paragraph(html.escape(text),styles['Title' if kind=='title' else 'Heading2' if kind=='h' else 'BodyText']))
tmp=R/'tmp';tmp.mkdir(exist_ok=True)
def footer(c,doc):
    c.setFont('Helvetica',8);c.setFillColor(colors.HexColor('#52616b'))
    c.drawString(44,24,'SIMULATION | Stationary-measurement comparison | 27 November 2026')
    c.drawRightString(A4[0]-44,24,str(doc.page))
doc=SimpleDocTemplate(str(tmp/'text.pdf'),pagesize=A4,leftMargin=44,rightMargin=44,topMargin=38,bottomMargin=40,
    title='PPM stationary-measurement comparison')
doc.build(flow,onFirstPage=footer,onLaterPages=footer)
writer=PdfWriter();writer.append(tmp/'text.pdf')
for p in sorted((R/'figures').glob('*.pdf')):writer.append(p)
out=R/'STATIONARY_MEASUREMENT_COMPARISON.pdf'
with open(out,'wb') as f:writer.write(f)
assert all((p.extract_text() or '').strip() for p in PdfReader(out).pages)
print('Built',len(PdfReader(out).pages),'pages:',out)
