"""Binary Gaussian elimination retaining a certificate in the original columns."""
def canonical(columns):
    pivots = {}
    for vector, certificate in columns:
        while vector:
            pivot = vector.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = (vector, certificate)
                break
            row, witness = pivots[pivot]
            vector ^= row
            certificate ^= witness
    return list(pivots.values())

def shortened(columns, mask):
    """Find supported combinations whose restriction to mask vanishes."""
    pivots = {}
    kernel = []
    for vector, certificate in columns:
        rest = vector & mask
        while rest:
            pivot = rest.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = (rest, vector, certificate)
                break
            restricted_row, row, witness = pivots[pivot]
            rest ^= restricted_row
            vector ^= row
            certificate ^= witness
        else:
            if vector:
                kernel.append((vector, certificate))
    return kernel
