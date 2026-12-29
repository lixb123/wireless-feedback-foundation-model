from pathlib import Path
import sys,json,ctypes as C,zlib
import numpy as np
soft=C.CDLL(str(Path('front.dll').resolve())).soft
soft.argtypes=[C.c_void_p]*3;soft.restype=None
def quant(raw):
 b=C.create_string_buffer(504);f=C.create_string_buffer(1008)
 soft(raw,b,f)
 t=np.frombuffer(b.raw,'u1');q=np.stack((t&15,t>>4),1).astype(int)
 return np.where(q>=8,q-16,q).reshape(21,48),np.frombuffer(f.raw,'i1').reshape(21,48),zlib.crc32(b.raw)
codes={3:(7,5),4:(15,11),5:(19,29),6:(43,61),7:(109,79)}
tables={k:np.array([[1-2*((i&m).bit_count()%2) for m in codes[k]] for i in range(1<<k)]) for k in codes}
