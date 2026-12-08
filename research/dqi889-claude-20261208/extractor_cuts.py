# SPDX-License-Identifier: Apache-2.0
"""Four source-level cuts for the QV2 DQI generator (confluent_ext.py / endnode.py). Width unchanged (889).

Hook, in a COPY of component.py, immediately after `inst = CE.install(V7)`:

    sys.path.insert(0, r'<folder of this file>')
    import extractor_cuts; extractor_cuts.install(CE, V7, inst, cuts='ABCD')

Static CCX/CCZ/CSWAP removed per cut (expected from the source; confirm with the circuit statistics):
  A  186  return of single(a), a = 1, 2: d register is 1 + P0(alpha_a) n there, X-measure it (CZ-only repair)
  C   84  hoist_block4 keeps T = m'_0 live over step 4 instead of dropping and rebuilding it (2 calls x 42)
  B  168  e-terms of heads 0..2 of the end chain at 0 come from values the hoist block holds (needs S66, S67)
  D   42  end node F10: Karatsuba (3 products instead of 4), same peak width
Every text edit must match exactly once, otherwise install() raises and nothing is built.
Status: algebra checked in stand-alone models; NOT yet run through kickmix or the official simulator.
Run cuts one at a time first ('A', then 'AC', 'ACB', 'ACBD') with the usual extrt / full round-trip checks.
"""
import inspect
import textwrap

SAVING = {'A': 186, 'B': 168, 'C': 84, 'D': 42}
STATE = {'CE': None, 'end_words': None, 'const': None}


def sub(src, old, new, tag):
    found = src.count(old)
    if found != 1:
        raise AssertionError(f'extractor_cuts {tag}: expected exactly one match, found {found}: {old!r}')
    return src.replace(old, new)


# ------------------------------------------------------------------ text transforms (pure functions)
def source_single(src):                                                     # cut A
    return sub(src,
               "        self.half('B', words[0], W1, carry, W2, 0, a, True)\n",
               "        if a in (1, 2): _xc_single_return(self, words, a, W1, W2, carry)\n"
               "        else: self.half('B', words[0], W1, carry, W2, 0, a, True)\n", 'A')


def source_hoist(src, keep_t, end_hoist):                                   # cuts C and B
    old3 = 'viewB(0, True); make_T(0); shareB(0); inplace0(True); drop_T(0); viewB(0, False)'
    old5 = 'viewB(0, True); make_T(0); inplace0(False); drop_T(0); viewB(0, False)'
    new3 = ('viewB(0, True); make_T(0); shareB(0); inplace0(True); '
            + ('_xc_end_hoist(self, b, T, p1w); ' if end_hoist else '')
            + ('' if keep_t else 'drop_T(0); ') + 'viewB(0, False)')
    new5 = ('viewB(0, True); ' + ('' if keep_t else 'make_T(0); ')
            + 'inplace0(False); drop_T(0); viewB(0, False)')
    return sub(sub(src, old3, new3, 'hoist step 3'), old5, new5, 'hoist step 5')


def source_pass(src):                                                       # cut B, both directions
    return sub(src, 'lin(b, head, fwd); xor_product(b, mh, n, e); lin(b, head, inv)',
               'if k >= _xc_skip(self): lin(b, head, fwd); xor_product(b, mh, n, e); lin(b, head, inv)', 'B pass')


def source_f10(src):                                                        # cut D
    src = sub(src,
              '    xor_product(b, p1, d1, Ui)\n'
              '    t1 = b.alloc_qubits(12); xor_product(b, p0, d1, t1); xor_product(b, p1, d0, t1)\n',
              '    t1 = b.alloc_qubits(12); xor_product(b, p1, d1, t1); b.cx(t1, Ui)\n'
              '    b.cx(p0, p1); b.cx(d0, d1); xor_product(b, p1, d1, t1); b.cx(d0, d1); b.cx(p0, p1)\n', 'D products')
    return sub(src,
               '    t0 = b.alloc_qubits(12); xor_product(b, p0, d0, t0)\n',
               '    t0 = b.alloc_qubits(12); xor_product(b, p0, d0, t0); b.cx(t0, t1)\n', 'D middle term')


# ------------------------------------------------------------------ helpers the patched code calls
def _single_return(self, words, a, W1, W2, carry):
    """Cut A. Same first steps as the current reverse half; then the d register equals 1 + P0(alpha_a) n."""
    from tower_inverse import phase_product
    CE = STATE['CE']
    b, head = self.b, words[0]
    b.swap(W1, carry)
    self.RQ.public_scale(b, carry, CE._kappa(0) ^ CE._kappa(a))
    if a == 1:
        self.b_term(head, W1, W2, self.g0(1, 0))      # the e half of J_A[2] alone (one K product, 99)
    self.RQ.node_view(b, head, a)
    b.x(carry[0])                                     # carry = P0(alpha_a) n
    m = b.alloc_bits(24)
    b.hmr(carry, m)
    phase_product(b, head, W1, m, self.A.tensor24(CE.DELTA))
    b.free(m)
    self.RQ.node_view(b, head, a)
    b.x(carry[0])                                     # carry = K one, as the old code left it


def _end_constant(CE, EN):
    F = CE.F
    pi = EN.pass_constants(CE.SLOT_NODE, True)[1]
    k0, k1 = CE._kappa(0), CE._kappa(1)
    c = F.mul(EN._sqrt(pi[3]), F.invert(F.mul(k0, F.mul(k1, k1))))
    return c, EN.const_rows(c), EN.const_rows(F.invert(c))


def _end_hoist(self, b, T, p1w):
    """Cut B. Here p1w = Nm(0) and T = m'_0. S67 ^= c (Nm(0) S66 + m'_0); the reverse hoist call undoes it."""
    if STATE['end_words'] is None:
        return
    S66, S67 = STATE['end_words']
    c, times_c, times_c_inverse = STATE['const']
    self.lin(b, S66, times_c)
    self.xp(b, S66, p1w, S67)                          # 42
    self.lin(b, S66, times_c_inverse)
    self.add_scaled(b, T, S67, c)


def _skip(chain_pass):
    return 3 if chain_pass.at_zero and STATE['end_words'] is not None else 0


def _repatch(cls, name, transform, **extra):
    original = getattr(cls, name)
    src = transform(textwrap.dedent(inspect.getsource(original)))
    env = original.__globals__
    env.update(extra)
    local = {}
    exec(compile(src, f'<extractor_cuts {cls.__name__}.{name}>', 'exec'), env, local)
    setattr(cls, name, local[name])


def _wrap_keys(V7, inst):
    prefix0, closing0 = V7.emit_key_prefix, V7.emit_key_closing

    def prefix(builder, syndromes, *args, **kw):
        STATE['end_words'] = (syndromes[66], syndromes[67])
        return prefix0(builder, syndromes, *args, **kw)

    def closing(builder, record, *args, **kw):
        STATE['end_words'] = (record['syndromes'][66], record['syndromes'][67])
        try:
            return closing0(builder, record, *args, **kw)
        finally:
            STATE['end_words'] = None

    V7.emit_key_prefix, V7.emit_key_closing = prefix, closing
    inst['prefix'], inst['closing'] = prefix, closing


# ------------------------------------------------------------------ cut E (separate hook, least tested)
PLACE = {13: 34, 15: 38, 16: 48}                       # node -> t (alpha = t + theta); all other nodes keep t = 2a
CHART_C = {13: (999, 54), 15: (999, 54), 16: (3774, 4084)}   # rank-one boundary charts c; t0 = (c0 ^ 1, c1)


def place(a):
    return PLACE.get(a, 2 * a)


def source_hb4_coeffs(src):
    return sub(src, '((2 * a) ^ r) | (1 << 12)', '(_xc_t(a) ^ r) | (1 << 12)', 'E hoist coefficients')


def install_places(CE):
    """Cut E, -180 expected. Call AFTER terminal_guard.patch(...) and BEFORE `inst = CE.install(V7)`.
    Moves nodes 13, 15, 16 so that their boundary chart updates cost 84 instead of 99 (12 updates)."""
    import endnode as EN
    import fused_crt_synthesis as Syn
    import raw_query_extractor as RQ
    import projected_derivative, wronskian_potential, aligned_wronskian, aligned_native, rank_one_endpoint
    assert set(PLACE) <= set(CE.ALIGNED)
    F, DELTA = CE.F, CE.DELTA
    kappa_of_t = lambda t: DELTA ^ F.mul(t, t) ^ t
    CE._kappa = EN._kappa = lambda i: kappa_of_t(place(i))
    CE._alpha = lambda i: place(i) | (1 << 12)
    CE.Ext.g0 = staticmethod(lambda a, b: CE._sqrt(place(a) ^ CE._kappa(a) ^ CE._kappa(b) ^ DELTA))
    _repatch(CE.Ext, '_hb4_coeffs', source_hb4_coeffs, _xc_t=place)
    Syn.node = lambda i: (place(i), kappa_of_t(place(i)))     # CE.install wraps this with SLOT_NODE
    RQ.node = lambda i: (place(i), kappa_of_t(place(i)))
    RQ.node_view = lambda builder, word, index: RQ.add_scaled(builder, word[12:], word[:12], place(index))
    M = projected_derivative.M
    kap = lambda a: 2048 ^ M.mul(place(a), place(a)) ^ place(a)
    chain = (projected_derivative, wronskian_potential, aligned_wronskian, aligned_native, rank_one_endpoint)
    for module in chain:
        assert hasattr(module, 'kap'), module.__name__
        module.kap = kap
    original_data = rank_one_endpoint.data

    def data():
        table = {a: dict(v) for a, v in original_data().items()}
        for a, c in CHART_C.items():
            table[a].update(c=list(c), t=[c[0] ^ 1, c[1]], fully_split=1)
        return table

    rank_one_endpoint.data = data
    for a in (0, 1, 12, 13, 14, 15, 16):
        assert CE._kappa(a) == EN._kappa(a) == Syn.node(a)[1] == aligned_native.kap(a) == rank_one_endpoint.kap(a), a
    print('EXTRACTOR_CUTS E places', PLACE, 'expected static paid removed 180', flush=True)


def install(CE, V7, inst, cuts='ABCD'):
    import endnode as EN
    assert cuts and set(cuts) <= set(SAVING)
    STATE['CE'] = CE
    # configuration the algebra relies on: node 2 enters with carry = K one and has no e-term of its own (hoisted),
    # node 1 is not hoisted (its single step carries the e-term), hoist_block4 is the block in use.
    assert CE.CARRY_ERASE and CE.STAGE_B and 2 in CE.HOIST_NODES and 1 not in CE.HOIST_NODES
    if 'A' in cuts:
        _repatch(CE.Ext, 'single', source_single, _xc_single_return=_single_return)
    if 'B' in cuts or 'C' in cuts:
        _repatch(CE.Ext, 'hoist_block4', lambda s: source_hoist(s, 'C' in cuts, 'B' in cuts), _xc_end_hoist=_end_hoist)
    if 'B' in cuts:
        STATE['const'] = _end_constant(CE, EN)
        _repatch(EN.Pass, 'forward', source_pass, _xc_skip=_skip)
        _repatch(EN.Pass, 'reverse', source_pass, _xc_skip=_skip)
        _wrap_keys(V7, inst)
    if 'D' in cuts:
        _repatch(EN.SeqEnd, 'forward', source_f10)
    print('EXTRACTOR_CUTS', cuts, 'expected static paid removed', sum(SAVING[c] for c in cuts), flush=True)
