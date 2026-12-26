"""A compact witness set: 108 binary rings on 440 vertices."""
from itertools import product
from rings import kernels, mul, trace


def certificate():
    matrices = kernels(3, [1]*3, [[2, 1, 1], [1, 3, 1], [1, 1, 1]])
    values = set()
    for bits in product('XY', repeat=10):
        word = ''.join(bits)
        if word == min(word[k:]+word[:k] for k in range(len(word))):
            acc = matrices[word[0]]
            for letter in word[1:]:
                acc = mul(acc, matrices[letter])
            value = trace(acc) % 10007
            assert value not in values
            values.add(value)
            yield word, value
    assert len(values) == 108


if __name__ == '__main__':
    print('word,trace_mod_10007')
    for row in certificate():
        print(*row, sep=',')
