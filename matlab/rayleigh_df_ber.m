function ber = rayleigh_df_ber(modem, snrDb, lambda, combiner, method)
% Exact expectation evaluated by deterministic quadrature over SNR.
% The SC expansion is useful for cross-checks. The CDF path is stable at high SNR.
arguments
    modem (1,1) struct
    snrDb (1,:) double {mustBeFinite}
    lambda (1,:) double {mustBePositive,mustBeFinite}
    combiner (1,1) string {mustBeMember(combiner,["SC","MRC"])}
    method (1,1) string {mustBeMember(method,["cdf","expansion"])} = "cdf"
end
n = (numel(lambda)-1)/2;
assert(n == fix(n), 'lambda must contain 1 + 2*N entries.');
[coefficients, rates] = ber_kernel(modem);
[serCoefficients, serRates] = ser_kernel(modem);
ber = zeros(size(snrDb));

for i = 1:numel(snrDb)
    rho = 10^(snrDb(i)/10)/(n+1);
    first = rho*lambda(2:n+1);
    fail = serCoefficients.' * (1 ./ (1 + serRates*first));
    means = rho*lambda([1,n+2:end]);
    fail = [0, fail];

    if combiner == "MRC"
        transform = ones(size(rates));
        for j = 1:numel(means)
            transform = transform .* (fail(j) + (1-fail(j))./(1+rates*means(j)));
        end
    elseif method == "expansion"
        transform = sc_expansion(rates, means, 1-fail);
    else
        transform = sc_cdf_transform(rates, means, fail);
    end
    ber(i) = coefficients.' * transform;
end
end

function transform = sc_cdf_transform(rates, means, fail)
if numel(means) == 1
    transform = 1 ./ (1+rates*means);
    return
end
% E[exp(-s*gamma)] = integral exp(-t)*F_gamma(t/s) dt. Composite
% quadrature resolves the near-origin fades and avoids alternating sums.
persistent t quadrature
if isempty(t)
    edges = [0 1e-5 1e-4 1e-3 0.01 0.1 0.5 2 5 12 24 48 72];
    [x, w] = gauss_legendre(14);
    widths = diff(edges);
    t = reshape(x*widths + edges(1:end-1), 1, []);
    quadrature = reshape(w*widths, [], 1) .* exp(-t.');
end
gamma = t ./ rates;
cdf = ones(size(gamma));
for j = 1:numel(means)
    arg = -gamma/means(j);
    cdf = cdf .* (-expm1(arg) + fail(j)*exp(arg));
end
transform = cdf * quadrature;
end

function transform = sc_expansion(rates, means, success)
% Inclusion-exclusion applied to the product CDF, then term-wise integration.
branches = numel(means);
transform = zeros(size(rates));
for mask = 1:2^branches-1
    included = logical(bitget(uint32(mask), 1:branches));
    rate = sum(1./means(included));
    coefficient = (-1)^(nnz(included)-1)*prod(success(included));
    transform = transform + coefficient ./ (1+rates/rate);
end
end

function [coefficients, rates] = ber_kernel(modem)
k = modem.bits;
m = modem.order;
if modem.family == "PSK"
    % Average Hamming loss over all cyclic offsets of the transmitted symbol.
    indices = (1:m).';
    loss = zeros(1,m/2);
    for offset = 1:m/2
        targets = 1+mod(indices-1+offset, m);
        loss(offset) = mean(modem.distance(sub2ind([m,m],indices,targets)));
    end
    phi = (1:2:m-1)*pi/m;
    [coefficients, rates] = angular_kernel(pi-phi, k*sin(phi).^2, ...
        diff([0,loss])/k);
    return
end
if modem.family == "QAM"
    modem = constellation("PAM", sqrt(m));
    k = modem.bits;
    m = modem.order;
end
% Threshold-crossing probabilities telescope to exact Gray bit losses.
crossing = zeros(1,m-1);
for tx = 1:m
    for d = 1:tx-1
        rx = tx-d;
        crossing(d) = crossing(d) + modem.distance(tx,rx) - modem.distance(tx,rx+1);
    end
    for d = 1:m-tx
        rx = tx+d;
        crossing(d) = crossing(d) + modem.distance(tx,rx) - modem.distance(tx,rx-1);
    end
end
keep = find(crossing);
distance = 2*keep-1;
[coefficients, rates] = angular_kernel(repmat(pi/2,size(keep)), ...
    3*k*distance.^2/(m^2-1), crossing(keep)/(m*k));
end

function [coefficients, rates] = ser_kernel(modem)
m = modem.order;
k = modem.bits;
switch modem.family
    case "PAM"
        [coefficients,rates] = angular_kernel(pi/2, 3*k/(m^2-1), 2*(1-1/m));
    case "QAM"
        q = 2*(1-1/sqrt(m));
        [coefficients,rates] = angular_kernel([pi/2,pi/4], ...
            [1,1]*3*k/(2*(m-1)), [2*q,-q^2]);
    case "PSK"
        phi = pi/m;
        [coefficients,rates] = angular_kernel(pi-phi, k*sin(phi)^2, 1);
end
end

function [coefficients, rates] = angular_kernel(limits, scales, prefactors)
[x,w] = gauss_legendre(64);
rates = reshape(scales ./ sin(x*limits).^2, [], 1);
coefficients = reshape(w*(limits.*prefactors/pi), [], 1);
end
