"""Identify the full physical normalization as a polynomial multiplication map."""

from collections import Counter
import json
from locator_weight_chart import dot_field_rows, field_columns
from normalization_block_inputs import WORK
from normalization_product_trace import WIDTH, CONSTANT
from polynomial_karatsuba import Basis, bits, dual_vectors, parity_sum
from residues import gf


FIELD = 12
SIZE = 35 * FIELD
DIM = SIZE * 2
MASK = (1<<SIZE)-1


def load(filename):
    return json.loads((WORK/filename).read_text(encoding='utf-8'))


def sides(terms,k):
    columns=[0]*(WIDTH+1+len(terms))
    for i,row in enumerate(k):
        for j in bits(row):
            columns[j] ^= 1<<i
    return columns[:WIDTH+1], [(term,col) for term,col in zip(terms,columns[WIDTH+1:],strict=True) if col]


def choose_coordinates(d,cert,chart):
    leading=gf.pw(chart['locator']['normalized_fixed_coefficient'],-1)
    d=[r for i in range(0,SIZE,FIELD) for r in dot_field_rows(field_columns(leading),d[i:i+FIELD])]
    live=(CONSTANT-1) ^ sum(1<<q for q in cert['clean_at_start'])
    inputs=Basis()
    affine=[]
    def use(row):
        v=row&live
        n=len(inputs.vectors)
        inputs.add(v)
        if len(inputs.vectors)!=n:
            affine.append(bool(row&CONSTANT))
    for row in d:
        use(row)
    if len(inputs.vectors)!=SIZE:
        raise ValueError('The locator coefficient rows are not independent')
    for slot in cert['sites']:
        for row in slot['coordinates']['right']:
            use(int(row,16))
    right_ports=len(inputs.vectors)-SIZE
    for q in bits(live):
        use(1<<q)
    if len(inputs.vectors)!=DIM:
        raise ValueError('The two coefficient banks do not account for the live dimension')
    dual=dual_vectors(inputs.vectors)
    origin=parity_sum(dual,sum(1<<i for i,b in enumerate(affine) if b))
    return inputs, dual, origin, right_ports


def right_coefficient_basis(value_cols):
    basis=Basis()
    for col in value_cols:
        basis.add(col)
    return basis


def run():
    physical=load('normalization-block-inputs.json')
    chart=load('paired-physical-chart.json')
    symbols=load('full-normalization-symbols.json')
    d=symbols['output']['D']
    k=symbols['output']['K']
    streams, effects=sides(symbols['terms'],k)
    inputs,dual,origin,right=choose_coordinates(d,physical,chart)
    live=(CONSTANT-1) ^ sum(1<<q for q in physical['clean_at_start'])
    var_shape=Counter()
    bivariates=[]
    same_side=[]
    cross=[]
    linear=[parity_sum(streams[:WIDTH],col) for col in dual]
    constant=parity_sum(streams,origin | CONSTANT)
    slot_map=Counter()
    slot_ports={}
    ranges=load('full-normalization-trace.json')['bilinear_effects']
    for item,output in effects:
        if item['op']!=49 or (item['left']|item['right'])>=CONSTANT:
            raise ValueError('An amplitude bit is not a degree-two Boolean polynomial')
        a = inputs.coordinates(item['left'] & live)
        b = inputs.coordinates(item['right'] & live)
        aa=(item['left']&origin).bit_count()&1
        bb=(item['right']&origin).bit_count()&1
        if aa:
            for j in bits(b):
                linear[j]^=output
        if bb:
            for j in bits(a):
                linear[j]^=output
        if aa&bb:
            constant^=output
        sides_key=''.join('D' if v < 1<<SIZE else 'R' if not (v&MASK) else 'X' for v in (a,b))
        var_shape[sides_key]+=1
        slot=next(i for i,r in enumerate(ranges) if r['start']<=item['pc']<=r['end'])
        slot_map[slot,sides_key]+=1
        ar,br=slot_ports.setdefault(slot,([],[]))
        ar.extend((a&MASK,b&MASK))
        br.extend((a>>SIZE,b>>SIZE))
        bivariates.append((a,b,output))
        a0,a1,b0,b1=a&MASK,a>>SIZE,b&MASK,b>>SIZE
        if a0 and b1:cross.append((a0,b1,output))
        if a1 and b0:cross.append((b0,a1,output))
        if a1 and b1:same_side.append((a1,b1,output))
    print('Operand types',dict(var_shape),'right ports',right,flush=True)
    print('Regions',dict(slot_map),flush=True)
    cumulative=Basis()
    layout=[]
    for i,(left,right_side) in sorted(slot_ports.items()):
        right_basis=right_coefficient_basis(right_side)
        left_basis=right_coefficient_basis(left)
        for x in right_basis.vectors:
            cumulative.add(x)
        covered=sorted({j//FIELD for v in left_basis.vectors for j in bits(v)})
        layout.append(dict(group=i,left_rank=len(left_basis.vectors),right_rank=len(right_basis.vectors),
                           cumulative_right_rank=len(cumulative.vectors),locator_coordinates=covered))
    print('Bilinear rank inventory',layout,flush=True)

    def matrix(z,include_initial=False):
        rows=linear[SIZE:].copy() if include_initial else [0]*SIZE
        for a,b,c in cross:
            if (z&a).bit_count()&1:
                for i in bits(b):
                    rows[i]^=c
        return tuple(rows)

    pure=rank_mat(matrix(0,True))
    unit_slices=[matrix(1<<(i*FIELD)) for i in range(35)]
    x_reduced=[rank_mat(v) for v in unit_slices]
    x_reference=[rank_mat(matrix(1<<(i*FIELD),True)) for i in range(35)]
    print('Pure R quadratics',len(same_side),'Affine_R',pure,'M_j ranks',x_reduced,'M_monic+x^j ranks',x_reference,flush=True)
    rows=[tuple(sum((column>>i&1)<<j for j,column in enumerate(m)) for i in range(SIZE))
          for m in unit_slices]
    # Both arguments of the shift relation include one common inactive word.
    # The single shift needs 33 adjacent pairs. A step of two leaves the two
    # parity chains independent, as expected for a characteristic-two jet.
    inactive=SIZE-len(cumulative.vectors)
    shifts={}
    for step in (1,2,4):
        shift=Basis()
        for first,second in zip(rows,rows[step:]):
            for a,b in zip(first,second,strict=True):
                shift.add(a | (b<<SIZE))
        shifts[step]=dict(rank=len(shift.vectors),active_pair_dimension=2*(SIZE-inactive)-len(shift.vectors),
                          needed_dimension=(34-step)*12)
    print('Convolution shifts',shifts,flush=True)

    common={}
    for q,name in [(0,'D_monic'),(1,'D_monic_plus_1'),(1<<(34*FIELD),'D_monic_plus_x34')]:
        origin_cols=matrix(q,True)
        origin_basis=right_coefficient_basis(origin_cols)
        if len(origin_basis.vectors)!=SIZE:
            continue
        columns=tuple(origin_basis.coordinates(1<<i) for i in range(SIZE))
        def M(d):
            s=matrix(d)
            return tuple(parity_sum(s,q) for q in columns)
        T=M(1<<FIELD)
        U=M(1)
        J=M(1<<(34*FIELD))
        comp=lambda a,b:tuple(parity_sum(a,v) for v in b)
        relation=dict(R_1=rank_mat(U),R_x=rank_mat(T),R_top=rank_mat(J),
                      one_x_commute=(comp(U,T)==comp(T,U)),x_top_commute=(comp(T,J)==comp(J,T)))
        if rank_mat(U)==SIZE:
            ub=right_coefficient_basis(U)
            U_inv=tuple(ub.coordinates(1<<i) for i in range(SIZE))
            forward=comp(T,U_inv)
            powers=[tuple(1<<i for i in range(SIZE))]
            for _ in range(35):
                powers.append(comp(powers[-1],forward))
            relation['polynomial_matches']=[i for i in range(35)
                    if comp(M(1<<(i*FIELD)),U_inv)==powers[i]]
            relation['last_matches_affine']=(powers[35] == U_inv)
        common[name]=relation
    result=dict(sha256=physical['sha256'],raw_banks=len(inputs.vectors),initial_crt_right_ports=right,
                type_count=var_shape,region_types={str(k):v for k,v in slot_map.items()},
                rank_affine=pure,ranks_homogeneous=x_reduced,ranks_with_leading=x_reference,
                nodes=common, right_pure_terms=len(same_side),right_rank=len(cumulative.vectors),layout=layout,
                adjacent_shift=shifts[1],aftermath_shifts=shifts)
    (WORK/'normalization-product-model.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(result),flush=True)


def rank_mat(vectors):
    return len(right_coefficient_basis(vectors).vectors)


if __name__=='__main__':
    run()
