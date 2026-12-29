function fixtures(voxit_repo, wav_dir, out_dir)
% Reference output of the MATLAB SAcC code, and the model data bundled in R/sysdata.rda.
% Run through tools/matlab/run.sh.
maxNumCompThreads(1);   % sum() of a long vector otherwise depends on the number of cores in its last bits
E = [fullfile(voxit_repo, 'EllisPitchTracker') filesep];
addpath(E, fullfile(voxit_repo, 'Voxit'));
% autocorr.c without fused multiply-add, so that the reference does not depend on the processor
mex('-silent', 'CFLAGS=$CFLAGS -ffp-contract=off', '-outdir', out_dir, fullfile(E, 'autocorr.c')); addpath(out_dir);

[P, ~] = config_read_srs([E 'conf' filesep 'rats_sr8k_bpo6_sb24_k10.config']);
P = config_default(P);                                  % the settings of SAcCWrapper.m
P.pca_file = 'waux/pca_sr8k_bpo6_sb24_k10.mat';
P.wgt_file = 'waux/py_sub_qtr_rats_keele_sr8k_bpo6_sb24_k10_ep5_h100.wgt';
P.norms_file = 'waux/py_tr_keele_rbf_pinknoise_sr8000_bpo6_nchs24_k10.norms';
P.pcf_file = [E 'waux/py_pitch_candidates_freqz.txt'];
P.n_s = 5; P.dirSAcC = E; P.verbose = 0;

d = fullfile(out_dir, '_model'); mkdir(d);
m = load([E P.pca_file], 'mapping'); put(d, 'mapping', cat(2, m.mapping{:}));   % lags x (10 per channel)
[b, a, t] = bpfiltbank(8000, 100, 6, 24, 8, 2, 2); put(d, 'b', b); put(d, 'a', a); put(d, 'delay', t);
[IH, HO, HB, OB] = readmlpwts([E P.wgt_file], 240, 100, 68); [ofs, sca] = readmlpnorms([E P.norms_file], 240);
put(d, 'ih', IH); put(d, 'ho', HO); put(d, 'hb', HB); put(d, 'ob', OB); put(d, 'ofs', ofs); put(d, 'sca', sca);
put(d, 'freqs', dlmread(P.pcf_file));
% The filters of resample(x, p, q) before scaling, their sum and then from their centre outwards. They depend on max(p, q) only.
for m = [2:64 147 160 189 441]
    h = firls(20 * m, [0 1/m 1/m 1], [1 1 0 0]) .* kaiser(20 * m + 1, 5)'; put(d, sprintf('filter%d', m), [sum(h) h(10 * m + 1:end)]);
end

cases = {'addf8', 'arctic_a0007', 'a1', 'vaiueo2d', 'addf8x6'};
for k = 1:numel(cases)
    f = fullfile(wav_dir, [cases{k} '.wav']); [x, fs] = audioread(f); x = x(:, 1);
    [p, lobs, pvx, times] = SAcC_main(f, P, '');
    copyfile(f, out_dir); [p2, ~] = SAcCWrapper(fullfile(out_dir, [cases{k} '.wav']));
    assert(isequaln(p, p2));
    d = fullfile(out_dir, cases{k}); mkdir(d);
    put(d, 'x', x); put(d, 'fs', fs); put(d, 'f0', p); put(d, 'pvx', pvx); put(d, 'times', times);
    put(d, 'lobs', lobs(1:5:end, :));
    y = resample(x, 8000, fs); put(d, 'resampled', y(1:7:end));
    fprintf('%s done\\n', cases{k});
end
% Other sampling frequencies, claimed for the start of one recording; the last has no stored filter
[x, ~] = audioread(fullfile(wav_dir, 'a1.wav')); x = x(1:30000, 1); d = fullfile(out_dir, 'rates'); mkdir(d); put(d, 'x', x);
for fs = [11025 12000 22050 24000 32000 48000 51200 88200 96000 37800 7350 44056]
    f = fullfile(out_dir, 'r.wav'); audiowrite(f, x, fs, 'BitsPerSample', 16);
    [p, ~, pvx] = SAcC_main(f, P, ''); put(d, sprintf('f0_%d', fs), p); put(d, sprintf('pvx_%d', fs), pvx);
end
end

function put(d, n, v)
fid = fopen(fullfile(d, sprintf('%s_%dx%d.bin', n, size(v, 1), size(v, 2))), 'w', 'ieee-le');
fwrite(fid, v, 'double'); fclose(fid);
end
