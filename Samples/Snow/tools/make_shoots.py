"""Generate coverage and lighting masks for eight short Norway spruce shoots.

The mask is independent of the snow meshes. R stores grazing illumination,
G a value for fresh growth, B distinguishes the woody axis, A is coverage.
Units below are pixels at 2 px/mm. Requires only the Python standard library.
"""
from math import ceil, cos, hypot, pi, sin
from pathlib import Path
from random import Random
from struct import pack
from zlib import compress, crc32

tile_w, tile_h = 256, 512
size = 1024
data = bytearray(size * size * 4)
rng = Random(503980)
uniform = rng.uniform


def stroke(a, b, r0, r1, lighting):
    """Project a tapered segment, preserving fractional pixel coverage."""
    x0, y0 = a
    x1, y1 = b
    u, v = x1-x0, y1-y0
    length = max(.01, hypot(u, v))
    u, v = u/length, v/length
    steps = max(1, ceil(length * 1.37))
    for k in range(steps+1):
        t = k/steps
        x, y = x0+u*(length*t), y0+v*(length*t)
        r = r0+(r1-r0)*t
        if x < 3 or x >= tile_w-3 or y < 2 or y >= tile_h-4:
            continue
        normal = (-v, u)
        for j in range(-ceil(r), ceil(r)+1):
            px, py = round(x+normal[0]*j), round(y+normal[1]*j)
            if not (2 <= px < tile_w-2 and 2 <= py < tile_h-2):
                continue
            d = abs(normal[0]*(px-x)+normal[1]*(py-y))
            alpha = int(255*min(1, max(0, r+.5-d)))
            addr = 4*((oy+py)*size+ox+px)
            if alpha > 153 or alpha >= data[addr+3]:
                for i in range(3):
                    data[addr+i] = int(lighting[i]*(.79+.21*t))
            data[addr+3] = max(data[addr+3], alpha)


def shoot(point, direction, length, count, thickness):
    dx, dy = sin(direction), cos(direction)
    bend = uniform(-.127, .127)
    def place(s):
        along = s*length
        side = bend*s*s*length
        return point[0]+dx*along+dy*side, point[1]+dy*along-dx*side

    # Golden-angle phyllotaxis, foreshortened according to the angle out
    # of the plane. Back needles are rendered first. The tips curve upward.
    ph = uniform(0, 2*pi)
    for face in [-1, 1]:
        if face == 1:
            for j in range(8):
                stroke(place(j/8), place((j+1)/8), thickness*(1-j/12),
                       thickness*(1-(j+1)/12), (85, 39, 224))
        for k in range(count):
            theta = k*2.39996323+ph+uniform(-.39,.39)
            if cos(theta)*face < 0:
                continue
            t = (k+uniform(0,1))/count
            x, y = place(t)
            extent = uniform(24,56)*(1-.26*t)
            spread = (.87-.61*t**6)*sin(theta)
            lift = uniform(.36,.86)+t**5*.33
            side = (dy*spread+dx*lift)*extent
            up = (-dx*spread+dy*lift)*extent
            half = x+.51*side+dy*spread*3, y+.51*up-dx*spread*3
            width = uniform(.82,1.67)
            light = uniform(.43,.88)+.104*cos(theta)
            tint = (int(244*light),int(147*t+49*light),int(32*light))
            stroke((x,y), half, width*.76, width, tint)
            stroke(half, (x+side,y+up), width, .039, tint)
    return place


for index in range(8):
    ox, oy = index%4*tile_w, index//4*tile_h
    end = uniform(425,455)
    origin = (tile_w/2, 1)
    main = shoot(origin, uniform(-.08,.08), end, rng.randrange(244,387), 3.6)
    for side in (-1, 1):
        branches = rng.randrange(3, 7)
        for j in range(branches):
            t = .019+(j+uniform(.07,.86))/branches*.71
            x, y = main(t)
            # Avoid clipped tips on either edge of the card.
            width = (tile_w-x if side==1 else x)-49
            angle = uniform(.26,.64)
            length = min(width/sin(angle),uniform(93,187))
            shoot((x,y), side*angle, length, int(length*.77), 2.45)

def chunk(tag, payload):
    return pack(">I",len(payload))+tag+payload+pack(">I",crc32(tag+payload))

rows = b"".join(b"\0"+data[i:i+size*4] for i in range(0,len(data),size*4))
png = (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR",pack(">2I5B",size,size,8,6,0,0,0))
       + chunk(b"IDAT",compress(rows,9)) + chunk(b"IEND",b""))
(Path(__file__).resolve().parents[1]/"assets"/"Shoots.png").write_bytes(png)
