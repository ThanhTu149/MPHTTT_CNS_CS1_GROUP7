function ber = rayleigh_df_ber(modem, snrDb, lambda, combiner, method, relayModel)
% Average BER for Gray modulation and selective DF over flat Rayleigh links.
% lambda = [lambda_SD, lambda_SR(1:N), lambda_RD(1:N)].
% "paper" uses the link-average SER of Bao and Kong for relay activation.
% "symbol" conditions on the common transmitted symbol before averaging.
% "expansion" is the SC closed-form reference at moderate SNR. Use "cdf"
% for the stable SC calculation. MRC uses the product Laplace transform.
arguments
    modem (1,1) struct
    snrDb (1,:) double {mustBeFinite}
    lambda (1,:) double {mustBePositive,mustBeFinite}
    combiner (1,1) string {mustBeMember(combiner,["SC","MRC"])}
    method (1,1) string {mustBeMember(method,["cdf","expansion"])} = "cdf"
    relayModel (1,1) string {mustBeMember(relayModel,["paper","symbol"])} = "paper"
end
n = (numel(lambda)-1)/2;
assert(n >= 0 && n == fix(n), 'lambda must contain 1 + 2*N entries.');
[bitLimits, bitScales, bitWeights, symbolLimits, symbolScales, symbolWeights] = kernels(modem);
if relayModel == "paper"
    bitWeights = mean(bitWeights,1);
    symbolWeights = mean(symbolWeights,1);
end
% Mirror-symmetric PAM points and symmetric QAM pairs share both kernels.
% PSK SER is rotationally invariant, so one averaged Hamming row suffices.
[groups,~,members] = unique([bitWeights,symbolWeights],"rows");
probabilities = accumarray(members,1)/numel(members);
nBitWeights = size(bitWeights,2);
[angularRates, angularWeights] = angular_samples(bitLimits,bitScales);
ber = zeros(size(snrDb));
for i = 1:numel(snrDb)
    rho = 10^(snrDb(i)/10)/(n+1);
    first = rho*lambda(2:n+1);
    means = rho*lambda([1,n+2:end]);
    firstKernel = exponential_angle(symbolLimits,symbolScales,first);
    for g = 1:size(groups,1)
        loss = groups(g,1:nBitWeights);
        fail = [0, groups(g,nBitWeights+1:end)*firstKernel];
        if combiner == "SC" && method == "expansion"
            value = sc_closed(loss,bitLimits,bitScales,means,1-fail);
        else
            if combiner == "SC"
                transform = sc_cdf_transform(angularRates,means,fail);
            else
                transform = mrc_transform(angularRates,means,fail);
            end
            % Reshape one column per angular integral. The Hamming weights
            % combine the signed threshold increments only after averaging.
            angle = sum(angularWeights .* reshape(transform,size(angularWeights)),1);
            value = loss*angle.';
        end
        ber(i) = ber(i) + probabilities(g)*value;
    end
end
end

function transform = sc_cdf_transform(rates,means,fail)
if numel(means) == 1
    transform = 1 ./ (1+rates*means);
    return
end
% Integration by parts, followed by t = s*gamma, avoids alternating sums:
% L_SC(s) = integral_0^infty exp(-t)*F_SC(t/s) dt.
persistent t quadrature
if isempty(t)
    edges = [0 1e-5 1e-4 1e-3 0.01 0.1 0.5 2 5 12 24 48 72];
    [x,w] = gauss_legendre(14);
    widths = diff(edges);
    t = reshape(x*widths+edges(1:end-1),1,[]);
    quadrature = reshape(w*widths,[],1).*exp(-t.');
end
gamma = t./rates;
cdf = ones(size(gamma));
for j = 1:numel(means)
    arg = -gamma/means(j);
    % Treat inactive relays as an atom at zero. expm1 resolves small CDFs
    % of active Rayleigh branches, including the always-active direct link.
    cdf = cdf.*(-expm1(arg)+fail(j)*exp(arg));
end
transform = cdf*quadrature;
end

function transform = mrc_transform(rates,means,fail)
% MRC sums independent branch SNRs given the transmitted symbol. The
% transform of an inactive/active relay is a mixture of 1 and an exponential.
transform = ones(size(rates));
for j = 1:numel(means)
    transform = transform.*(fail(j)+(1-fail(j))./(1+rates*means(j)));
end
end

function value = sc_closed(loss,limits,scales,means,success)
% Expand the product CDF; a nonempty subset yields one exponential term.
% Use moderate SNR because subtracting terms loses precision in the tail.
branches = numel(means);
assert(branches <= 20, 'Use method "cdf" for more than 19 relays.');
value = 0;
for mask = 1:2^branches-1
    included = logical(bitget(uint32(mask),1:branches));
    effectiveMean = 1/sum(1./means(included));
    signAndProbability = (-1)^(nnz(included)-1)*prod(success(included));
    value = value + signAndProbability*(loss*exponential_angle(limits,scales,effectiveMean));
end
end

function values = exponential_angle(limits,scales,means)
% Average (1/pi)*integral_0^limit exp(-scale*gamma/sin(theta)^2) dtheta
% over the exponential link. Let A=scale*mean and r=sqrt(A/(1+A)).
% The primitive is (limit-r*atan2(sin(limit),r*cos(limit)))/pi.
% Rationalize 1-r and use the atan2 angle-difference identity for accuracy.
a = scales.'*means;
r = sqrt(a./(1+a));
delta = 1./(1+a+sqrt(a.*(1+a)));
s = sin(limits.');
c = cos(limits.');
phase = atan2(s+zeros(size(r)),r.*c);
difference = atan2(-delta.*s.*c,r.*c.^2+s.^2);
values = (delta.*phase+difference)/pi;
end

function [bitLimits,bitScales,bits,symbolLimits,symbolScales,symbols] = kernels(modem)
m = modem.order;
k = modem.bits;
if modem.family == "PSK"
    % Rotational invariance holds for detection, but Gray Hamming losses
    % need averaging over all transmitted indices for each cyclic offset.
    indices = (1:m).';
    loss = zeros(1,m/2);
    for offset = 1:m/2
        targets = 1+mod(indices-1+offset,m);
        loss(offset) = mean(modem.distance(sub2ind([m,m],indices,targets)));
    end
    phi = (1:2:m-1)*pi/m;
    bitLimits = pi-phi;
    bitScales = k*sin(phi).^2;
    bits = diff([0,loss])/k; % Two symmetric phase tails cancel the factor 1/2.
    symbolLimits = bitLimits(1);
    symbolScales = bitScales(1);
    symbols = 1;
    return
end
axisModem = modem;
if modem.family == "QAM"
    axisModem = constellation("PAM",sqrt(m));
end
side = axisModem.order;
neighbors = 2*ones(side,1);
neighbors([1,end]) = 1;
crossing = threshold_weights(axisModem.distance);
distances = 1:2:2*side-3;
bitLimits = repmat(pi/2,size(distances));
if modem.family == "PAM"
    bitScales = 3*k*distances.^2/(m^2-1);
    bits = crossing/k;
    symbolLimits = pi/2;
    symbolScales = bitScales(1);
    symbols = neighbors;
else
    bitScales = 3*k*distances.^2/(2*(m-1));
    i = 1+mod((0:m-1).',side);
    q = 1+floor((0:m-1).'/side);
    % The two axes share fading, so average the conditional product Q^2.
    bits = (crossing(i,:)+crossing(q,:))/k;
    symbolLimits = [pi/2,pi/4];
    symbolScales = [1,1]*bitScales(1);
    symbols = [neighbors(i)+neighbors(q),-neighbors(i).*neighbors(q)];
end
end

function crossing = threshold_weights(distance)
% Crossing one more boundary changes the Gray loss by a signed increment.
% Summing those increments down each side equals the actual Hamming loss.
m = size(distance,1);
crossing = zeros(m,m-1);
for tx = 1:m
    for d = 1:tx-1
        rx = tx-d;
        crossing(tx,d) = crossing(tx,d)+distance(tx,rx)-distance(tx,rx+1);
    end
    for d = 1:m-tx
        rx = tx+d;
        crossing(tx,d) = crossing(tx,d)+distance(tx,rx)-distance(tx,rx-1);
    end
end
end

function [rates,weights] = angular_samples(limits,scales)
% Craig's angular representation is common to Q, Q^2 and PSK phase tails.
[x,w] = gauss_legendre(64);
rates = reshape(scales./sin(x*limits).^2,[],1);
weights = w*(limits/pi);
end
