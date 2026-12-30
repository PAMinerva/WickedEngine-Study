"""Rebuild Snow's two original GLBs with Python 3 (no dependencies).
Coordinate convention in the modeller is Y up and +Z forward. Export flips Z.
Joint origins are deliberately authored at the pivots used by Walker.
"""
from collections import defaultdict
from math import cos, sin, sqrt, pi, tau, copysign
from pathlib import Path
import json
import struct
import zlib
from math import dist

out = Path(__file__).resolve().parents[1] / "assets"
out.mkdir(exist_ok=True)
palette = {
    "parka": ("bc5822", .70, 0), "hem": ("6e3824", .71, 0),
    "stripe": ("c9c4a4", .53, 0), "pants": ("363938", .88, 0),
    "sole": ("161616", .78, 0), "leather": ("514133", .53, 0),
    "pack": ("475146", .79, 0), "wool": ("433c32", .95, 0),
    "straps": ("1a1e1e", .77, 0), "brass": ("a0967e", .35, .39),
    "visor": ("b07c45", .14, .62), "rubber": ("c4371e", .35, .04),
    "edge": ("292c2c", .78, 0), "zip": ("70716b", .42, .62),
    "webbing": ("393e34", .79, 0), "piping": ("8b4022", .71, 0),
}
parts = {}
def part(name, position):
    global buckets
    buckets = defaultdict(lambda: [[], [], [], []])
    parts[name] = (position, buckets)

def unit(n):
    length = max(1e-10, sqrt(sum(x*x for x in n)))
    return tuple(x/length for x in n)

def surface(mat, rows, cols, pos):
    p, normal, idx, tex = buckets[mat]
    width=max(sum(dist(pos(i,j),pos(i+1,j)) for i in range(cols)) for j in range(rows+1))
    tile=.32 if mat=='rubber' else .147
    repeats=max(1,round(width/tile))
    depth=0
    for j in range(rows+1):
        if j: depth+=dist(pos(0,j), pos(0,j-1))
        for i in range(cols+1):
            v = pos(i, j)
            a, b = pos(i-1, j), pos(i+1, j)
            c, d = pos(i, max(j-1,0)), pos(i, min(j+1,rows))
            x, y, z = [k-l for k,l in zip(b,a)]
            u, w, t = [k-l for k,l in zip(d,c)]
            nx, ny, nz = unit((w*z-t*y,t*x-u*z,u*y-w*x))
            p.append((v[0],v[1],-v[2]))
            tex.append((i*repeats/cols,depth/tile))
            normal.append((nx,ny,-nz))
            if i and j:
                k = len(p)-1
                idx.extend([k-cols-2,k-cols-1,k,k-cols-2,k,k-1])

def loft(mat, rings, sides=24, box=1, rib=0):
    def point(i,j):
        x,y,z,rx,rz = rings[j]
        angle = tau*i/sides
        r = 1+rib*cos(angle*12)
        def signed(v):
            return copysign(abs(v)**box,v)
        return x+r*rx*signed(cos(angle)), y, z+r*rz*signed(sin(angle))
    surface(mat,len(rings)-1,sides,point)

def oval(mat,x,y,z,w,h,d,box=1,rib=0,n=16):
    rings=[]
    for i in range(11):
        a = (i/10-.5)*(pi-.004)
        r = cos(a)**box
        rings.append((x,y+h*copysign(abs(sin(a))**box,a),z,w*r,d*r))
    loft(mat,rings,n,box,rib)

def fabric(normal):
    # Tileable warp/weft with softer broad wrinkles. Images are embedded in
    # the GLB to keep it a single, reusable asset.
    def chunk(tag, payload):
        return struct.pack(">I", len(payload))+tag+payload+struct.pack(">I", zlib.crc32(tag+payload))
    size=128
    def thread(x,y):
        u,v=tau*x/size,tau*y/size
        weave=cos(u*32+sin(v*16))*.54+cos(v*32+cos(u*16))*.46
        fold=cos(4*v+sin(2*u))+cos(5*u+sin(3*v))*cos(3*v)*.62+sin(14*v+3*u)*.43
        return .68*weave+.86*fold
    data=bytearray()
    for y in range(size):
        data.append(0)
        for x in range(size):
            if normal:
                n=unit((.174*(thread(x-1,y)-thread(x+1,y)), .174*(thread(x,y+1)-thread(x,y-1)),1))
                data.extend(round(127.5*(1+k)) for k in n)
            else:
                g=min(255,int(232+13*thread(x,y)))
                data.extend((g,g,g))
    return (b"\x89PNG\r\n\x1a\n"+chunk(b"IHDR",struct.pack(">2I5B",size,size,8,2,0,0,0))
            +chunk(b"IDAT",zlib.compress(data,9))+chunk(b"IEND",b""))

def write(name):
    data = {"asset":{"version":"2.0","generator":"Wicked Engine / Snow"},
            "scene":0,"scenes":[{"nodes":[]}],"nodes":[],"meshes":[],
            "materials":[],"buffers":[],"bufferViews":[],"accessors":[]}
    binary = bytearray()
    if name=="Explorer.glb":
        data["textures"]=[{"source":0},{"source":1}]
        data["images"]=[]
        for i in range(2):
            png=fabric(i)
            data["images"].append({"name":("Cloth_Base","Cloth_Normal")[i],
                "bufferView":len(data["bufferViews"]),"mimeType":"image/png"})
            data["bufferViews"].append({"buffer":0,"byteOffset":len(binary),"byteLength":len(png)})
            binary.extend(png+b"\0"*((-len(png))%4))
    def accessor(items, index=False):
        start = len(binary)
        if index:
            binary.extend(struct.pack(f"<{len(items)}I", *items))
        else:
            for v in items:
                binary.extend(struct.pack("<"+"f"*len(v), *v))
        a = {"bufferView":len(data["bufferViews"]),"componentType":5125 if index else 5126,
             "count":len(items),"type":"SCALAR" if index else "VEC"+str(len(items[0]))}
        if not index:
            a.update(min=list(map(min,zip(*items))),max=list(map(max,zip(*items))))
        data["bufferViews"].append({"buffer":0,"byteOffset":start,"byteLength":len(binary)-start})
        data["accessors"].append(a)
        return len(data["accessors"])-1
    materials = {}
    for key, ((x,y,z), primitives) in parts.items():
        data["scenes"][0]["nodes"].append(len(data["nodes"]))
        data["nodes"].append({"mesh":len(data["meshes"]),"name":key,"translation":[x,y,-z]})
        mesh = {"name":"mesh_"+key,"primitives":[]}
        for mat,(p,n,indices,tex) in primitives.items():
            if mat not in materials:
                materials[mat]=len(materials)
                rgb,rough,metal = palette[mat]
                colour=[(b/255)**2.2 for b in bytes.fromhex(rgb)]
                data["materials"].append({"name":mat,"pbrMetallicRoughness":{
                    "baseColorFactor":colour+[1],"roughnessFactor":rough,"metallicFactor":metal}})
                if mat in ("hem","parka","stripe","pack","pants","straps","wool","edge","webbing","leather","piping"):
                    data["materials"][-1]["normalTexture"]={"index":1,"scale":.62 if mat!="wool" else .85}
                    data["materials"][-1]["pbrMetallicRoughness"]["baseColorTexture"]={"index":0}
            attrs={"POSITION":accessor(p),"NORMAL":accessor(n)}
            if name=="Explorer.glb":
                attrs["TEXCOORD_0"]=accessor(tex)
            mesh["primitives"].append({"attributes":attrs,
                "indices":accessor(indices,True),"material":materials[mat]})
        data["meshes"].append(mesh)
    data["buffers"].append({"byteLength":len(binary)})
    meta=json.dumps(data,separators=(',',':')).encode()
    meta+=b" "*((-len(meta))%4)
    header=struct.pack("<4sIIII",b"glTF",2,28+len(meta)+len(binary),len(meta),0x4e4f534a)
    # Standard GLB header, JSON chunk and one BIN chunk.
    blob=header+meta+struct.pack("<I4s",len(binary),b"BIN\0")+binary
    (out/name).write_bytes(blob)
    print(name,len(blob),"bytes")
    parts.clear()

part("Ball",(0,0,0))
lat=80
loft("rubber",[(0,sin(a),0,cos(a),cos(a)) for a in
    [(i/lat-.5)*(pi-.00001) for i in range(lat+1)]],128)
write("Ball.glb")

def cloth(mat, profile, phase, creases=.035, sides=32, box=.89, z=0.0, x=0.0):
    """Sewn shell around body-space sections, with diagonal compression folds."""
    rings=[]
    for a,b in zip(profile,profile[1:]):
        count=max(1, round((b[0]-a[0])*69))
        rings.extend(tuple(u+(v-u)*j/count for u,v in zip(a,b)) for j in range(count))
    rings.append(profile[-1])
    def point(i,j):
        a=tau*i/sides
        y,w,d=rings[j]
        cuff=max(0.,sin(pi*j/(len(rings)-1)))**.45
        f=115*y+2.75*cos(2*a+phase)+1.4*sin(4*a-3*y)
        g=61*y-1.6*sin(3*a+9*y+phase)
        scale=1+creases*cuff*(.74*cos(f)+.38*cos(2*f)+sin(g)+.56*cos(a*7+phase-4*y))
        def signed(c): return copysign(abs(c)**box,c)
        return (x+w*scale*signed(cos(a)),y+.0058*cuff*sin(a*3+phase+y*19),
                z+d*scale*signed(sin(a)))
    surface(mat,len(rings)-1,sides,point)

def cord(mat,points,radius,count=7):
    def cross(a,b):
        x,y,z=a
        u,v,w=b
        return y*w-z*v,z*u-x*w,x*v-y*u
    def point(i,j):
        p=points[j]
        a=points[max(0,j-1)]
        b=points[min(len(points)-1,j+1)]
        tangent=unit(tuple(x-y for x,y in zip(b,a)))
        ref=(0,0,1) if abs(tangent[2])<.9 else (0,1,0)
        side=unit(cross(tangent,ref))
        up=cross(side,tangent)
        t=tau*i/count
        return tuple(v+radius*(u*cos(t)+w*sin(t)) for v,u,w in zip(p,side,up))
    surface(mat,len(points)-1,count,point)

def loop(mat,x,y,z,w,d,r,box=.86):
    def b(v): return copysign(abs(v)**box,v)
    cord(mat, [(x+w*b(cos(i*tau/44)),y,z+d*b(sin(i*tau/44))) for i in range(45)],r)

# Shell, storm flap and articulated collar. The hip pivot is above the hem.
part("Torso",(0,.87,0))
cloth("parka",[(-.086,.188,.144),(-.079,.221,.169),(-.027,.221,.17),(.025,.209,.154),
              (.13,.183,.143),(.19,.178,.128),(.225,.194,.15),(.316,.2,.153),(.391,.215,.157),
              (.464,.215,.142),(.512,.214,.123),(.547,.178,.108),(.572,.104,.082)],.52,.024,52)
loop("piping",0,-.076,0,.222,.168,.005)
cloth("edge",[(.081,.193,.161),(.115,.20,.162),(.167,.195,.152),(.179,.177,.138)],1.9,.015)
oval("straps",0,.13,.159,.05,.024,.016,.42)
oval("webbing",.009,.128,.179,.027,.014,.006,.48)
cord("piping",[(0,-.071,.165),(0,.148,.157),(0,.249,.157),(0,.411,.167),(0,.496,.143),
               (0,.571,.135),(0,.61,.112)],.009)
cord("edge",[(.006,.17,.159),(.006,.312,.164),(.005,.4,.166),(.005,.50,.143),(.005,.59,.131)],.0046)
oval("zip",.018,.477,.155,.006,.023,.004,.48)
cloth("hem",[(.478,.118,.089),(.549,.158,.147),(.594,.148,.142),(.624,.133,.137)],.61,.043,42,z=-.011)
cloth("parka",[(.504,.152,.136),(.571,.16,.145),(.604,.153,.143)],.66,.03,44,z=-.014)
loop("piping",0,.606,-.014,.149,.143,.005)
# Rucksack, back panel, hip belt and shoulder harness.
oval("edge",0,.309,-.154,.159,.298,.061,.55)
cloth("pack",[(-.003,.103,.08),(.024,.158,.104),(.143,.167,.112),(.261,.164,.106),
              (.394,.164,.105),(.495,.146,.094),(.535,.127,.084),(.546,.057,.061)],4.64,.027,48,.67,-.239)
cloth("edge",[(.001,.109,.092),(.022,.151,.117),(.061,.164,.122),(.084,.166,.12)],1.3,.018,32,.64,-.24)
cloth("webbing",[(.43,.123,.094),(.464,.167,.118),(.505,.17,.124),(.554,.149,.116),
                 (.583,.11,.086),(.595,.061,.049)],3.56,.022,40,.64,-.244)
loop("straps",0,.467,-.244,.165,.119,.006,.63)
loop("edge",0,.536,-.244,.157,.12,.004,.64)
oval("zip",.068,.514,-.366,.006,.019,.005,.54)
# Raised front pocket and its zipper.
cloth("pack",[(.088,.083,.012),(.108,.113,.035),(.224,.105,.047),(.332,.095,.038),
              (.376,.092,.03),(.392,.068,.017)],.9,.025,28,.69,-.343)
cord("straps",[(.03,.168,-.394),(.03,.25,-.394),(.03,.324,-.386),(.03,.36,-.38)],.004)
cord("brass",[(.03,.314,-.391),(.032,.29,-.398),(.042,.302,-.395)],.0028)
for side in [-1,1]:
    cord("straps",[(side*.091,.194,.113),(side*.139,.36,.146),(side*.164,.49,.108),
                   (side*.152,.542,.072),(side*.152,.552,-.071),(side*.122,.504,-.152)],.024)
    cord("webbing",[(side*.211,.15,.008),(side*.179,.282,.112),(side*.129,.339,.136)],.016)
    cord("piping",[(side*.052,.21,.152),(side*.118,.27,.139),(side*.129,.29,.137)],.004)
    oval("straps",side*.133,.443,.134,.021,.022,.015,.59)
    oval("webbing",side*.168,.122,-.032,.049,.051,.098,.69)
    oval("webbing",side*.156,.184,-.237,.046,.132,.093,.65)
    oval("straps",side*.171,.224,-.241,.035,.01,.093,.54)
    for h in (.138,.301):
        if side<0: loop("straps",0,h,-.235,.189,.128,.006,.64)
        oval("edge",side*.119,h,-.35,.032,.011,.011,.42)
        oval("brass",side*.125,h,-.362,.008,.01,.003,.43)
    cord("webbing",[(side*.088,.132,-.378),(side*.10,.28,-.368),
                    (side*.102,.358,-.37),(side*.102,.468,-.36),(side*.089,.552,-.353)],.011)
    oval("straps",side*.105,.377,-.377,.016,.022,.006,.47)
    oval("zip",side*.105,.378,-.383,.012,.003,.003,.58)
    cord("straps",[(side*.103,.365,-.378),(side*.11,.325,-.387),(side*.114,.255,-.38)],.006)
    cord("piping",[(side*.123,.117,-.344),(side*.144,.174,-.32),(side*.154,.31,-.317)],.003)
# Small strapped aluminium flask and a metal karabiner.
loft("edge",[(.168,.232,-.227,.034,.034),(.168,.339,-.227,.034,.034),
             (.168,.366,-.227,.025,.025),(.168,.38,-.227,.022,.022)],20)
oval("brass",.168,.379,-.227,.024,.013,.024,.6)
cord("brass",[(-.132+.016*cos(t*tau/20),.249+.033*sin(t*tau/20),-.357+.009*sin(t*tau/20))
                for t in range(21)],.004)
oval("piping",-.147,.245,-.356,.006,.016,.006,.68)

# Close-fitting insulated hood, face covering, ski goggles and adjustment cords.
part("Head",(0,1.589,0))
oval("edge",0,.002,.024,.097,.135,.108,.97,n=36)
cloth("parka",[(-.155,.079,.062),(-.103,.121,.113),(-.042,.118,.129),
               (.029,.115,.138),(.102,.103,.12),(.132,.073,.085),(.146,.026,.043),(.148,.003,.004)],
               2.67,.019,44,.94,-.018)
oval("edge",0,-.007,.086,.091,.11,.05,.89,n=32)
oval("wool",0,-.058,.096,.089,.061,.05,.84,n=32)
loop("straps",0,.027,-.004,.118,.148,.012,.92)
oval("straps",0,.028,.113,.099,.048,.045,.71,n=38)
oval("visor",0,.029,.127,.094,.038,.038,.75,n=38)
oval("edge",0,-.011,.141,.02,.014,.026,.66)
for side in [-1,1]:
    oval("edge",side*.114,.028,.023,.009,.018,.024,.54)
    cord("piping",[(0,.149,-.04),(side*.061,.137,-.02),(side*.094,.114,-.058),
                   (side*.103,.056,-.081),(side*.097,-.037,-.098),(side*.084,-.086,-.080)],.0035)
    cord("edge",[(side*.077,.101,.084),(side*.096,.039,.096),(side*.091,-.068,.11),
                 (side*.075,-.12,.105)],.006)
    cord("straps",[(side*.086,-.065,.104),(side*.097,-.113,.121),(side*.096,-.169,.145)],.0026)
    oval("edge",side*.095,-.108,.128,.007,.013,.008,.61)
for s in [-1,1]:
    suffix=".L" if s<0 else ".R"
    part("Arm"+suffix,(s*.205,1.376,0))
    cloth("parka",[(-.299,.054,.062),(-.262,.073,.076),(-.232,.068,.07),
                   (-.191,.069,.079),(-.088,.078,.084),(-.017,.078,.088),
                   (.031,.068,.075),(.057,.041,.045),(.066,.015,.022)],1.8*s,.036,32)
    cord("piping",[(s*.066,.017,.024),(s*.066,-.084,.044),(s*.054,-.171,.051),
                   (s*.052,-.217,.047)],.003)
    if s<0:
        oval("hem",s*.074,-.104,0,.009,.063,.056,.55)
        oval("straps",s*.083,-.103,.026,.004,.046,.006,.56)
        oval("brass",s*.086,-.076,.027,.004,.009,.004,.54)
    part("Sleeve"+suffix,(s*.241,1.1,0))
    cloth("parka",[(-.285,.054,.062),(-.242,.064,.068),(-.19,.075,.075),(-.142,.068,.072),
                   (-.048,.069,.076),(.018,.066,.073),(.052,.047,.049),(.061,.007,.008)],2.3*s,.05,30)
    oval("edge",0,-.256,0,.069,.034,.07,.63)
    loop("hem",0,-.227,0,.069,.069,.005)
    oval("straps",0,-.298,.012,.048,.077,.055,.73)
    oval("leather",0,-.349,.027,.043,.075,.061,.79)
    for k in range(4):
        oval("edge",-.013*s,-.389,.067-k*.025,.026,.043-.002*k,.014,.86,n=10)
    oval("edge",-s*.034,-.336,.068,.022,.046,.023,.82)
    part("Thigh"+suffix,(s*.107,.87,0))
    cloth("pants",[(-.43,.055,.061),(-.394,.082,.084),(-.353,.088,.096),(-.245,.084,.093),
                   (-.178,.092,.102),(-.109,.099,.108),(-.046,.092,.102),(.011,.087,.094),(.062,.071,.072)],s*.28,.033,32)
    oval("webbing",s*.081,-.19,.008,.024,.094,.069,.52)
    oval("edge",s*.087,-.121,.009,.024,.016,.072,.47)
    cord("edge",[(s*.094,-.078,-.059),(s*.079,-.205,-.056),(s*.076,-.294,-.045),
                 (s*.08,-.333,-.03),(s*.084,-.383,0)],.003)
    oval("edge",0,-.389,.045,.086,.073,.062,.76)
    part("Shin"+suffix,(s*.107,.477,0))
    cloth("pants",[(-.316,.064,.071),(-.244,.076,.083),(-.182,.083,.086),
                   (-.119,.09,.093),(-.084,.083,.083),(-.021,.078,.081),(.052,.077,.078)],s*1.63,.042,32)
    cloth("edge",[(-.371,.077,.076),(-.343,.078,.081),(-.295,.073,.079),
                  (-.261,.079,.084),(-.196,.08,.092),(-.159,.088,.093)],-s,.042,28)
    loop("straps",0,-.159,0,.089,.093,.006)
    loop("straps",0,-.305,0,.077,.08,.006)
    cord("webbing",[(s*.05,-.348,.064),(s*.052,-.299,.062),(s*.043,-.19,.084),
                     (s*.04,-.162,.081)],.005)
    part("Boot"+suffix,(s*.107,.10,0))
    oval("leather",0,.021,.007,.072,.126,.091,.65)
    oval("leather",0,-.021,.052,.072,.062,.141,.71)
    oval("edge",0,.056,.011,.077,.025,.089,.54)
    oval("straps",0,.013,-.082,.011,.052,.015,.53)
    oval("sole",0,-.065,.047,.075,.028,.147,.48, n=28)
    oval("sole",0,-.038,.147,.069,.034,.049,.65)
    oval("straps",0,-.049,-.045,.074,.022,.058,.71)
    for j in range(4):
        for side in [-1,1]:
            cord("wool",[(.044*side,.019*j,.126-.01*j),
                         (0,.021*j+.01,.142-.01*j),(-.044*side,.021*(j+1),.115-.01*j)],.0033)
            oval("brass",.048*side,.02*j,.126-.01*j,.005,.006,.006,.59,n=8)
    for j in range(8):
        oval("sole",0,-.094,-.07+.034*j,.064,.009,.011,.49,n=8)
write("Explorer.glb")
