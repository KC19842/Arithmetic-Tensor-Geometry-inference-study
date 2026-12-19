"""Generate a pin-corrected reading copy, leaving the V14 checksum tree untouched."""
import os
import re
from support import HERE, BASE, require, compare_or_write, save

REV="d8a83e95f2784780115951f4e26343f0de305676"
PREFIX="https://github.com/openai/math/blob/"
SRC=BASE/"unrestricted"
MIRROR=HERE/"pinned"
BLOBS={"main.tex":"0a77d073455e0aad605714aed0fc009598b633a6",
       "ew.tex":"d01621a9ee40b50e75f67fb29fc972f6affb6eda",
       "intro.tex":"badaa033ae1b8c48848922d57a6ac5d4e6aaebac"}
REMAP={
"main.tex#L622-L638":("L673-L691","Ordinary sum inequality","modular:eq:modsum"),
"main.tex#L1877-L1910":("L2030-L2064","Modular approximation of shared labels","modular:thm:modular-hyper"),
"main.tex#L1177-L1184":("L1279-L1288","Euclidean flats for modular comparison","modular:thm:flat"),
"main.tex#L424-L440":("L457-L475","Rank under a norm error and a divisible error","thm:robust-cut-rank"),
"main.tex#L401-L440":("L457-L475","Rank under a norm error and a divisible error","thm:robust-cut-rank"),
"main.tex#L612-L621":("L660-L668","Transport inequality","spatial:eq:price-transport"),
"main.tex#L753-L764":("L819-L832","Flat diagonal law","spatial:thm:flatlaw"),
"main.tex#L565-L589":("L619-L634","Spectral comparison and scalar extension","spatial:prop:spectral"),
"ew.tex#L35-L109":("L47-L58","Copying a common label","lem:submod"),
"ew.tex#L1-L54":("L161-L166","Mean width of a shared label","thm:flatlaw"),
"intro.tex#L34-L87":("L39-L94","Euclidean prices","thm:main")
}


def correction(url):
    base,old=url.rsplit("/",1)
    file=old.split("#")[0]
    lines,title,label=REMAP[old]
    new=base.replace(PREFIX+"main/",PREFIX+REV+"/")+"/"+file+"#"+lines
    return new,title,label,BLOBS[file]


def export(out):
    table=[]
    changed=set()
    pat=r"\[([^\]]+)\]\(([^)]+)\)"
    for path in sorted(SRC.rglob("*.md")):
        body=path.read_text(encoding="utf8")
        if PREFIX+"main/" in body:
            changed.add(path)
    for path in sorted(changed):
        body=path.read_text(encoding="utf8")
        suffix=path.relative_to(SRC)
        def replace(m):
            name,url=m.groups()
            if url.startswith(PREFIX+"main/"):
                fixed,title,label,blob=correction(url)
                table.append(dict(file=suffix.as_posix(),original=url,corrected=fixed,theorem=title,
                                  tex_label=label,blob=blob))
                return f"[{name}]({fixed})"
            if url.startswith(("https:","#")):
                return m.group(0)
            uri,sep,anchor=url.partition("#")
            target=(path.parent/uri).resolve()
            require(target.exists(),target)
            if target in changed:
                return m.group(0)
            dest=os.path.relpath(target,(MIRROR/suffix).parent).replace("\\","/").replace("../v14/","../")
            return "["+name+"]("+dest+sep+anchor+")"
        repaired=re.sub(pat,replace,body)
        require(PREFIX+"main/" not in repaired)
        outpath=out/suffix
        outpath.parent.mkdir(exist_ok=True,parents=True)
        outpath.write_text(repaired,encoding="utf8",newline="\n")
    require(len(table)==16 and len(changed)==4)
    save(out/"references.csv",table)
    print("Corrected references",len(table),flush=True)


if __name__=="__main__":
    compare_or_write(export,MIRROR)
