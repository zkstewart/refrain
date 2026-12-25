import sys,re,urllib.request,html
import xml.etree.ElementTree as ET
for p in sys.argv[1:]:
    try:
        d=urllib.request.urlopen(urllib.request.Request("https://www.ebi.ac.uk/europepmc/webservices/rest/%s/fullTextXML"%p,headers={"User-Agent":"Mozilla/5.0"}),timeout=60).read().decode()
        d=re.sub(r'<ref-list.*?</ref-list>','',d,flags=re.S)
        d=re.sub(r'</t[dh]>',' | ',d); d=re.sub(r'</(p|title|tr|caption|sec)>','\n',d)
        d=html.unescape(re.sub(r'<[^>]+>','',d)); d=re.sub(r'\n\s*\n+','\n',d)
        open(p+'.txt','w').write(d); print(p,len(d),d.strip()[:90].replace('\n',' '))
    except Exception as e: print(p,e)
