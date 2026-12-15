import gzip, struct, numpy as np
DT = {2: np.uint8, 4: np.int16, 8: np.int32, 16: np.float32, 64: np.float64, 256: np.int8, 512: np.uint16, 768: np.uint32}
def load(path):
    raw = gzip.open(path, 'rb').read() if path.endswith('.gz') else open(path, 'rb').read()
    h = raw[:348]
    dim = struct.unpack('<8h', h[40:56]); dt = struct.unpack('<h', h[70:72])[0]
    pix = struct.unpack('<8f', h[76:108]); off = int(struct.unpack('<f', h[108:112])[0])
    slope, inter = struct.unpack('<2f', h[112:120])
    srow = np.array(struct.unpack('<12f', h[280:328])).reshape(3, 4)
    shape = dim[1:1 + dim[0]]
    a = np.frombuffer(raw, dtype=DT[dt], count=int(np.prod(shape)), offset=off).reshape(shape, order='F').astype(np.float32)
    if slope not in (0, 1): a = a * slope + inter
    aff = np.vstack([srow, [0, 0, 0, 1]])
    return np.squeeze(a), aff, pix[1:4]
