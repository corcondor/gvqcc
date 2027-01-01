import numpy as np
def bitmap(x):
    return int.from_bytes(np.packbits(x,bitorder='little').tobytes(),'little')
