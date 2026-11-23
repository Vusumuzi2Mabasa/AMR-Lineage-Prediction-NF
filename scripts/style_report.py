from docx import Document
from docx.shared import Pt,RGBColor,Cm
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
import sys
p=sys.argv[1];d=Document(p)
for s in d.styles:
 if s.type==1:
  s.font.name='Calibri';s.font.color.rgb=RGBColor(0,0,0)
for s in d.sections:s.top_margin=s.bottom_margin=Cm(1.8)
for table in d.tables:
 prop=table._tbl.tblPr
 borders=OxmlElement('w:tblBorders')
 for name in ['top','left','bottom','right','insideH','insideV']:
  b=OxmlElement('w:'+name);b.set(qn('w:val'),'single');b.set(qn('w:sz'),'4');b.set(qn('w:color'),'D9D9D9');borders.append(b)
 prop.append(borders)
 for i,row in enumerate(table.rows):
  if i==0:row._tr.get_or_add_trPr().append(OxmlElement('w:tblHeader'))
  for cell in row.cells:
   shade=OxmlElement('w:shd');shade.set(qn('w:fill'),'DCE8EF' if i==0 else ('F6F6F6' if i%2==0 else 'FFFFFF'));cell._tc.get_or_add_tcPr().append(shade)
   for para in cell.paragraphs:
    for run in para.runs:run.font.size=Pt(9);run.font.color.rgb=RGBColor(0,0,0)
d.core_properties.author='Vusumuzi Mabasa';d.save(p)
