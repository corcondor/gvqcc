import numpy as np
def stream(words):
    B=words.reshape(-1,15,5)
    return np.concatenate([np.zeros_like(B[:,:1]),B],axis=1)
