function result = rayleigh_df_mc(modem, snrDb, lambda, combiner, settings)
% Selective DF with perfect per-symbol or whole-frame error detection.
% lambda contains S-D, all S-relay, then all relay-D average power gains.
arguments
    modem (1,1) struct
    snrDb (1,1) double {mustBeFinite}
    lambda (1,:) double {mustBePositive,mustBeFinite}
    combiner (1,1) string {mustBeMember(combiner,["SC","MRC"])}
    settings.frame (1,1) double {mustBeInteger,mustBePositive} = 1
    settings.seed (1,1) double {mustBeInteger,mustBeNonnegative} = 7
    settings.batch (1,1) double {mustBeInteger,mustBePositive} = 50000
    settings.maxSymbols (1,1) double {mustBeInteger,mustBePositive} = 500000
    settings.minErrors (1,1) double {mustBeInteger,mustBePositive} = 200
end
n = (numel(lambda)-1)/2;
assert(n == fix(n), 'lambda must contain 1 + 2*N entries.');
frame = settings.frame;
batchFrames = max(1, floor(settings.batch/frame));
maxFrames = floor(settings.maxSymbols/frame);
assert(maxFrames > 0, 'maxSymbols must contain at least one frame.');
stream = RandStream('mt19937ar', 'Seed', settings.seed);
rho = 10^(snrDb/10)/(n+1);
noiseStd = sqrt(1/(2*modem.bits*rho));
isPam = modem.family == "PAM";
nErrors = 0;
framesSent = 0;

while nErrors < settings.minErrors && framesSent < maxFrames
    frames = min(batchFrames, maxFrames-framesSent);
    tx = randi(stream, modem.order, frames, frame);
    x = reshape(modem.points(tx), frames, frame);
    gains = -log(max(rand(stream, frames, 1+2*n), realmin)) .* lambda;

    % Coherent phase compensation yields z = |h|*x + noise.
    directGain = gains(:,1);
    direct = receive(stream, x, directGain, noiseStd, isPam);
    if combiner == "SC"
        bestGain = directGain;
        combined = direct;
    else
        sumGain = directGain;
        combined = sqrt(directGain) .* direct;
    end

    for relay = 1:n
        firstGain = gains(:,1+relay);
        first = receive(stream, x, firstGain, noiseStd, isPam);
        relayTx = detect(modem, first ./ sqrt(firstGain));
        active = all(relayTx == tx, 2);
        secondGain = gains(:,1+n+relay);
        second = receive(stream, x, secondGain, noiseStd, isPam);

        if combiner == "SC"
            choose = active & secondGain > bestGain;
            combined(choose,:) = second(choose,:);
            bestGain(choose) = secondGain(choose);
        else
            combined = combined + (active .* sqrt(secondGain)) .* second;
            sumGain = sumGain + active .* secondGain;
        end
    end

    if combiner == "SC"
        rx = detect(modem, combined ./ sqrt(bestGain));
    else
        rx = detect(modem, combined ./ sumGain);
    end
    pair = sub2ind([modem.order modem.order], tx, rx);
    nErrors = nErrors + sum(modem.distance(pair), 'all');
    framesSent = framesSent + frames;
end

symbols = framesSent * frame;
bits = symbols * modem.bits;
result = struct('ber', nErrors/bits, 'errors', nErrors, 'bits', bits, ...
    'symbols', symbols, 'frames', framesSent);
end

function y = receive(stream, x, gain, noiseStd, isPam)
noise = randn(stream, size(x,1), size(x,2));
if ~isPam
    noise = noise + 1i*randn(stream, size(x,1), size(x,2));
end
y = sqrt(gain).*x + noiseStd*noise;
end
