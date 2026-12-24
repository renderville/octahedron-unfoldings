"""Locate statements in a local reference, with physical PDF page numbers."""
import re
import sys
from pypdf import PdfReader

doc = PdfReader(sys.argv[1])
pattern = re.compile(sys.argv[2], re.I)
print(len(doc.pages), 'pages')
for n, page in enumerate(doc.pages, 1):
    body = ' '.join(page.extract_text().split())
    for match in pattern.finditer(body):
        print(n, body[max(0,match.start()-60):match.end()+145])
