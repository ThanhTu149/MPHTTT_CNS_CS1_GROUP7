function check_project
% Deterministic edge cases and baseband-versus-theory comparisons.
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'matlab'));
cases = {"PAM",4; "PAM",16; "PAM",64; "QAM",4; "QAM",64; "PSK",4; "PSK",64};
for i = 1:size(cases,1)
    modem = constellation(cases{i,:});
    assert(abs(mean(abs(modem.points).^2)-1) < 1e-14);
    assert(isequal(detect(modem,modem.points), (1:modem.order).'));
end

pam = constellation("PAM",4);
snr = [0 10 20];
a = [0.4;3.6;10]*10.^(snr/10);
direct = [3/8,1/4,-1/8]*(1./(1+a+sqrt(a.*(1+a))));
assert(max(abs(rayleigh_df_ber(pam,snr,1,"SC")-direct)) < 1e-10);
assert(max(abs(rayleigh_df_ber(pam,snr,1,"MRC")-direct)) < 1e-10);

lambda = [1 2 2 2 3 3 3];
qam = constellation("QAM",4);
psk = constellation("PSK",4);
for combiner = ["SC","MRC"]
    qamBer = rayleigh_df_ber(qam,0:5:40,lambda,combiner);
    pskBer = rayleigh_df_ber(psk,0:5:40,lambda,combiner);
    assert(max(abs(qamBer-pskBer)./qamBer) < 2e-7, 'QPSK and 4-QAM disagree.');
end
equalMeans = 5*ones(1,7);
for family = ["PAM","QAM","PSK"]
    modem = constellation(family,16);
    sc = rayleigh_df_ber(modem,[0 10 20],equalMeans,"SC");
    scExpansion = rayleigh_df_ber(modem,[0 10 20],equalMeans,"SC","expansion");
    assert(max(abs(sc-scExpansion)./sc) < 2e-8);
    assert(all(rayleigh_df_ber(modem,[0 10 20],equalMeans,"MRC") < sc));
    scSymbol = rayleigh_df_ber(modem,[0 10 20],equalMeans,"SC","cdf","symbol");
    scClosed = rayleigh_df_ber(modem,[0 10 20],equalMeans,"SC","expansion","symbol");
    assert(max(abs(scSymbol-scClosed)./scSymbol) < 2e-8);
    assert(max(abs(rayleigh_df_ber(modem,snr,1,"SC","cdf","symbol") ...
        -rayleigh_df_ber(modem,snr,1,"SC"))) < 1e-14);
    for combiner = ["SC","MRC"]
        theory = rayleigh_df_ber(modem,12,lambda,combiner);
        mc = rayleigh_df_mc(modem,12,lambda,combiner,seed=19,maxSymbols=500000,minErrors=10000);
        assert(abs(mc.ber-theory) < 0.12*theory, 'Monte Carlo does not match theory.');
        fprintf('%s %s, 12 dB: theory %.6g, MC %.6g (%d errors)\n', ...
            family,combiner,theory,mc.ber,mc.errors);
    end
end
% Independent two-class 4-PAM calculation with outer and inner symbols
% (one versus two adjacent thresholds on each source-to-relay link).
paperPam = rayleigh_df_ber(pam,15,lambda,"SC");
symbolPam = rayleigh_df_ber(pam,15,lambda,"SC","cdf","symbol");
assert(abs(paperPam-0.00046386730859581) < 1e-12);
assert(abs(symbolPam-0.000494019288782495) < 1e-12);
assert(abs(rayleigh_df_ber(qam,10,lambda,"SC","cdf","symbol") ...
    -rayleigh_df_ber(qam,10,lambda,"SC")) < 1e-14);
rngCheck = rayleigh_df_mc(pam,15,lambda,"SC",seed=1007,maxSymbols=1000000,minErrors=2000001);
assert(abs(rngCheck.ber-symbolPam) < 4*rngCheck.standardError);
fprintf('4-PAM audit, 15 dB: paper %.8g, symbol %.8g, MC %.8g +/- %.3g SE\n', ...
    paperPam,symbolPam,rngCheck.ber,rngCheck.standardError);

tail = rayleigh_df_ber(pam,25:5:40,[1 2*ones(1,6) 3*ones(1,6)],"SC");
assert(all(tail > 0) && all(diff(tail) < 0) && tail(end) < 1e-12);
a = rayleigh_df_mc(qam,10,lambda,"SC",frame=1,seed=21,maxSymbols=50000,minErrors=500000);
b = rayleigh_df_mc(qam,10,lambda,"SC",frame=10,seed=21,maxSymbols=50000,minErrors=500000);
assert(a.bits == b.bits && b.frames == a.frames/10 && b.ber > a.ber);
fprintf('All MATLAB checks passed.\n');
end
