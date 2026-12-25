import sys,re,html
t=open(sys.argv[1],encoding='utf8',errors='replace').read()
t=re.sub(r'<ref-list.*?</ref-list>','',t,flags=re.S)
t=re.sub(r'</(td|th)>',' | ',t); t=re.sub(r'</(tr|p|title|caption|label)>','\n',t)
t=re.sub(r'<[^>]+>','',t); t=html.unescape(t)
t=re.sub(r'[ \t]+',' ',t); t=re.sub(r'\n\s*\n+','\n',t)
open(sys.argv[2],'w').write(t); print(sys.argv[2],len(t))
