import sys,re,html
d=open(sys.argv[1],errors='ignore').read()
d=re.sub(r'<(script|style|nav|header|footer).*?</\1>','',d,flags=re.S)
i=d.find('References</h2>'); d=d if i<0 else d[:i]
d=re.sub(r'</t[dh]>',' | ',d); d=re.sub(r'</(p|h\d|tr|div)>','\n',d)
d=html.unescape(re.sub(r'<[^>]+>','',d)); print(re.sub(r'\n\s*\n+','\n',d))
