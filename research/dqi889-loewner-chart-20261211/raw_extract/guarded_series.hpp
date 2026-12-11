// Independent of the secret valuation: only targets in the first half of this
// row are guaranteed to exist for every active valuation. Higher targets use
// the exact guarded recurrence supplied by the archived decoder.
namespace {
Vec polynomial_by_linear(const Vec& p, int root) {
    Vec result(p.size()+1);
    for (size_t i = 0; i < p.size(); ++i) {
        result[i] ^= mul(root,p[i]);
        result[i+1] ^= p[i];
    }
    return result;
}

const vector<Vec>& interpolation_columns(int n) {
    static map<int,vector<Vec>> cache;
    auto found = cache.find(n);
    if (found != cache.end()) return found->second;
    vector<Vec> columns;
    for (int i = 0; i < n; ++i) {
        Vec p{1};
        int den = 1;
        for (int j = 0; j < n; ++j) if (j != i) {
            p = polynomial_by_linear(p,j);
            den = mul(den,i^j);
        }
        const int inv = pw(den,4094);
        for (int& c : p) c = mul(c,inv);
        columns.push_back(p);
    }
    return cache.emplace(n,move(columns)).first->second;
}

void add_interpolated_product(const Vec& left, const Vec& right,
                              const Words& targets, int point) {
    for (const auto& term : product_terms) {
        const auto a = select_bits(term[0],left);
        const auto b = select_bits(term[1],right);
        Vec dest;
        int scale = 1;
        for (const auto& target : targets) {
            auto bits = select_bits(mul(scale,term[2]),target);
            dest.insert(dest.end(),bits.begin(),bits.end());
            scale = mul(scale,point);
        }
        const size_t begin = tape.size();
        for (size_t j = 1; j < a.size(); ++j) cx(a[j],a[0]);
        for (size_t j = 1; j < b.size(); ++j) cx(b[j],b[0]);
        const size_t prepared = tape.size();
        multiout({a[0],b[0]},dest);
        undo(begin,prepared);
    }
}

void guarded_coefficient(const Words& w, int stride, const Vec& frob,
                         int target, int mult, int predicate) {
    copy_selected(w[mult],bank_a,predicate);
    const int other = target-stride*mult;
    if (other == 0) add_linear(bank_a,w[target],frob);
    else bilinear(bank_a,frob,w[other],identity,w[target]);
    copy_selected(w[mult],bank_a,predicate);
}

void low_cross_band(const Words& w, int start, int live_end, int stride, int residue) {
    const int left_size = (start+stride-1-residue)/stride;
    const int stop = (live_end+stride-1-residue)/stride;
    if (left_size <= 0 || left_size >= stop) return;
    const int outputs = stop-left_size;
    const int rank = left_size+outputs-1;
    const int trivial = residue == 0;
    // Compare against the actual primitive counts of the scalar and
    // last-coordinate terms. All choices depend only on public tape dimensions.
    const int naive = outputs*(66*(left_size-trivial)+24*trivial);
    if (66*rank >= naive) {
        const Vec frob = basis_image(stride);
        for (int i = left_size; i < stop; ++i)
            for (int j = 0; j < left_size; ++j)
                guarded_coefficient(w,stride,frob,residue+stride*i,i-j,was_active);
        return;
    }
    Words targets;
    for (int i = left_size; i < stop; ++i) targets.push_back(w[residue+stride*i]);
    const auto& columns = interpolation_columns(rank);
    for (int point = 0; point < rank; ++point) {
        const size_t begin = tape.size();
        for (int v = 0; v < left_size; ++v) {
            const int coeff = pw(point,left_size-1-v);
            const int j = residue+stride*v;
            if (j == 0) {
                for (int bit = 0; bit < 12; ++bit)
                    if (coeff>>bit & 1) x(bank_b[bit]);
            } else add_scaled(w[j],bank_b,coeff);
        }
        for (int k = 1; k <= rank; ++k) {
            Vec image = basis_image(stride);
            for (int& v : image) v = mul(columns[point][k-1],v);
            add_linear(w[k],bank_c,image);
        }
        copy_selected(bank_b,bank_a,was_active);
        const auto controls = tape.size();
        add_interpolated_product(bank_a,bank_c,targets,point);
        undo(begin,controls);
    }
}

void invert_series_blocked(const Row& row) {
    const auto& w = row.moment_order;
    const int r = row.size();
    for (int stride : {2,4,16}) {
        const Vec frob = basis_image(stride);
        for (int end = 2*r; end > stride;) {
            const int start = max(stride,(end+stride-1)/stride);
            for (int j = end-1; j >= start; --j) {
                const int last = min(r,2*r-j);
                const bool common = last == r;
                const int flag = common ? was_active : within;
                if (!common) toggle_interval(1,last,within,row.borrow);
                const int limit = common ? (j-start)/stride : j/stride;
                for (int k = 1; k <= limit; ++k)
                    guarded_coefficient(w,stride,frob,j,k,flag);
                if (!common) toggle_interval(1,last,within,row.borrow);
            }
            const int live_end = min(end,r+1);
            for (int residue = 0; residue < stride; ++residue)
                low_cross_band(w,start,live_end,stride,residue);
            end = start;
        }
    }
}
} // namespace
