function RDMs = squareRDMs(RDMs)
% Minimal stand-in for rsatoolbox's squareRDMs (Nili et al. 2014), which the original analysis code called but
% which is not in its repository (it came from the lab's rsatoolbox copy, ConLearn/libs/rsatoolbox/Engines).
% Converts lower-triangle RDM vectors (as returned by pdist, one per page of a 1 x K x N array) to square RDMs
% with a zero diagonal; square inputs are returned with their diagonal set to zero; RDM structs are handled
% via their .RDM field. Only these behaviours are used by the CON analyses.
if isstruct(RDMs)
    for i = 1:numel(RDMs)
        RDMs(i).RDM = squareRDMs(RDMs(i).RDM);
    end
    return;
end
[r, c, n] = size(RDMs);
if r == c && r > 1
    for k = 1:n
        x = RDMs(:, :, k);
        x(logical(eye(r))) = 0;
        RDMs(:, :, k) = x;
    end
    return;
end
assert(r == 1 || c == 1, 'squareRDMs: expected RDM vectors or square RDMs');
K = r * c;
m = (1 + sqrt(1 + 8 * K)) / 2;
assert(m == round(m), 'squareRDMs: vector length %d is not n*(n-1)/2', K);
out = zeros(m, m, n);
for k = 1:n
    out(:, :, k) = squareform(reshape(RDMs(:, :, k), 1, []));
end
RDMs = out;
end
