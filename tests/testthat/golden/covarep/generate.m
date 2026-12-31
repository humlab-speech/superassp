function generate(golden_dir, out_dir)
% MATLAB COVAREP golden fixtures for the superassp covarepr wrappers.
% Reads cases.json (written by generate.R), runs the COVAREP per-file pipeline
% (COVAREP_feature_formant_extraction_perfile.m; see tools/covarepr_migration/SPIKE_NOTES.md)
% on each case and writes <out_dir>/<case>/<name>.dat (little-endian float64,
% column-major) plus shapes.json. generate.R turns shapes.json into manifest.json.
% Adapted from covarepr tools/matlab/fx_perfile.m, fx_hmpd.m, fx_vq.m, fx_vad.m, fx_env_te.m.
warning('off', 'all');
cases = jsondecode(fileread(fullfile(golden_dir, 'cases.json')));
for i = 1:numel(cases)
    c = cases(i);
    fprintf('=== case %s\n', c.id);
    d = fullfile(out_dir, c.id);
    if ~exist(d, 'dir'), mkdir(d); end
    run_case(c, golden_dir, d);
end
end

function run_case(c, golden_dir, d)
global CVP_LOG_U CVP_LOG_N
R = struct(); S = struct(); P = struct();
wavfile = fullfile(golden_dir, '..', '..', '..', '..', c.file);
[x, fs] = audioread(wavfile, [c.first c.last]);
x = x(:, 1);
x_raw = x;   % before the polarity multiplication (SE-VQ / MDQ run on the unflipped signal, as MATLAB VAT does)
N = numel(x);
% fingerprint of the decoded input, so R can check its loader against audioread
R.input_check = [N; sum(x); sum(x.^2); x(1); x(end)];
P.fs = fs; P.n = N; P.first = c.first; P.last = c.last;

F0min = 50; F0max = 500; hop = 10;

% 1. polarity (script: x = polarity_reskew(x, fs) * x)
pol = 1;
[R, S, ok, v] = step(R, S, 'polarity', @() polarity_reskew(x, fs));
if ok, pol = v; R.polarity = pol; end
x = pol * x;

% 2. SRH (script: pitch_srh(x, fs, F0min, F0max, hop ms))
f0 = []; vuv = []; tt = []; have_srh = false;
t0 = tic;
try
    [f0, vuv, srh, tt] = pitch_srh(x, fs, F0min, F0max, hop);
    R.srh_F0s = f0(:); R.srh_VUV = vuv(:); R.srh_SRHVal = srh(:); R.srh_time = tt(:);
    S.srh = 'ok'; have_srh = true;
catch e, S.srh = e.message; end
fprintf('srh %.1fs\n', toc(t0));

% 3. GCI: gci_sedreams with polarity argument 1, voiced-only filter + unique
GCI = [];
if have_srh
    try
        F0med = median(f0(f0 > F0min & f0 < F0max & vuv == 1));
        P.F0med = F0med;
        if isnan(F0med), error('no voiced frames: F0med is NaN'); end
        graw = gci_sedreams(x, fs, F0med, 1);
        g = round(graw * fs); g = g(:);
        g(g < 1 | isnan(g) | isinf(g)) = [];
        V = interp1(round(tt * fs), vuv, 1:length(x)); V(isnan(V)) = 0;
        g(V(g) < .5) = [];
        GCI = unique(g);
        R.gci_raw = graw(:); R.gci = GCI(:);        % gci in 1-based samples
        S.gci = 'ok';
    catch e, S.gci = e.message; GCI = []; end
else
    S.gci = 'skipped: srh failed';
end
fprintf('gci %d\n', numel(GCI));

% 4. IAIF (gci variant, as in the script) and VQ
p_gl = 2*round(fs/4000); p_vt = 2*round(fs/2000) + 4; P.p_gl = p_gl; P.p_vt = p_vt;
g_i = []; gd_i = [];
if numel(GCI) >= 2
    try
        [g_i, gd_i, a_i, ag_i] = iaif_gci(x, fs, GCI/fs, p_vt, p_gl, 0.99, 1);
        R.iaif_gci_g = g_i(:); R.iaif_gci_gd = gd_i(:); R.iaif_gci_a = a_i; R.iaif_gci_ag = ag_i;
        S.iaif_gci = 'ok';
    catch e, S.iaif_gci = e.message; g_i = []; end
else
    S.iaif_gci = 'skipped: fewer than 2 GCIs';
end
try
    [g, gd, a, ag] = iaif_ola(x, fs);
    R.iaif_ola_a = a; R.iaif_ola_ag = ag;
    if isfield(c, 'light') && c.light
        P.iaif_ola_g_gd = 'not stored (size budget); computed but dropped';
    else
        R.iaif_ola_g = g(:); R.iaif_ola_gd = gd(:);
    end
    S.iaif_ola = 'ok';
catch e, S.iaif_ola = e.message; end
if ~isempty(g_i)
    try
        [NAQ, QOQ, H1H2, HRF, PSP] = get_vq_params(g_i, gd_i, fs, GCI/fs);
        R.vq_NAQ = NAQ(:); R.vq_QOQ = QOQ(:); R.vq_H1H2 = H1H2(:); R.vq_HRF = HRF(:); R.vq_PSP = PSP(:);
        S.vq = 'ok';
    catch e, S.vq = e.message; end
else
    S.vq = 'skipped: no iaif_gci output';
end

% 5. peakslope, creak
[R, S, ok, v] = step(R, S, 'peakslope', @() peakslope(x, fs));
if ok, R.peakslope = v(:); end
try
    [pp, bn] = detect_creaky_voice(x, fs);
    R.creak_pp = pp; R.creak_bin = bn; S.creak = 'ok';
catch e, S.creak = e.message; end

% 6. VAD (script: VAD_Drugman(x, fs, false))
t0 = tic;
try
    [fin, mf, sj, nw, tv] = VAD_Drugman(x, fs, false);
    R.vad_final = fin(:); R.vad_mfcc = mf(:); R.vad_sadjadi = sj(:); R.vad_new = nw(:); R.vad_t = tv(:);
    S.vad = 'ok';
catch e, S.vad = e.message; end
fprintf('vad %.1fs\n', toc(t0));

% 7. CGDZP formants (script: formant_CGDZP(x, fs, 30, 10))
try
    [fp, tf] = formant_CGDZP(x, fs, 30, 10);
    R.cgdzp_formants = fp; R.cgdzp_t = tf(:); S.cgdzp = 'ok';
catch e, S.cgdzp = e.message; end

% 8. env_te at the cvp_env_te level, on a fixed input (flagged cases only):
% 3 Hann-windowed 400-sample frames (starts 1001, 2001, 3001), 512-point FFT.
if isfield(c, 'env_te') && c.env_te
    try
        L = 400; Nf = 512; starts = [1001 2001 3001];
        Sp = zeros(3, Nf);
        for k = 1:3, Sp(k, :) = fft(x(starts(k):starts(k)+L-1) .* hann(L), Nf).'; end
        [E, cc, nn] = env_te(Sp, 30, [], 513, 200, 2, 2);
        R.env_te_S_re = real(Sp); R.env_te_S_im = imag(Sp);
        R.env_te_E = E; R.env_te_cc = cc; R.env_te_n = nn;
        P.env_te = struct('order', 30, 'mode', 513, 'maxit', 200, 'prec', 2, 'presmooth_factor', 2, ...
            'starts', starts, 'winlen', L, 'dftlen', Nf, 'window', 'hann (symmetric)');
        S.env_te = 'ok';
    catch e, S.env_te = e.message; end
end

% 8b. MCEP chain of COVAREP_feature_extraction.m, end to end (trk_covarep_env_te):
% SRH f0 (0 -> 100) -> sin_analysis (harmonic, peak picking, dftlen 4096, spectra kept)
% -> hspec2spec -> env_te per unique order round(0.5*fs/f0) -> hspec2fwcep of the conjugated envelope.
% The envelope E is not stored (size budget); mcep and the TE orders are
% (one frame per SRH time; f0 = srh_F0s with 0 -> 100; checked below).
if have_srh
    try
        f0m = f0(:); f0m(f0m == 0) = 100;
        sopt = sin_analysis();
        sopt.fharmonic = true; sopt.use_ls = false; sopt.debug = 0;
        sopt.dftlen = 4096; sopt.frames_keepspec = true;
        frames = sin_analysis(x, fs, [tt(:), f0m], sopt);
        M = numel(frames); MCEP_ord = 24;
        MCEP = zeros(M, MCEP_ord + 1);
        TE_orders = round(0.5 * fs ./ [frames.f0]);
        spec = hspec2spec(vertcat(frames.S));
        TE_u = unique(TE_orders);
        for m = 1:numel(TE_u)
            idx = TE_u(m) == TE_orders;
            MCEP(idx, :) = hspec2fwcep(env_te(spec(idx, :), TE_u(m))', fs, MCEP_ord)';
        end
        if M ~= numel(tt), error('mcep: frame count differs from the SRH grid'); end
        R.mcep = MCEP; R.mcep_te = TE_orders(:);
        P.mcep = struct('f0min', F0min, 'f0max', F0max, 'hop_ms', hop, 'dftlen', 4096, 'order', MCEP_ord, ...
            'fharmonic', true, 'use_ls', false);
        S.mcep = 'ok';
    catch e, S.mcep = e.message; end
else
    S.mcep = 'skipped: srh failed';
end

% 9. HMPD with recorded random draws (covarepr replay: rand/randn logged in order)
hopt = hmpd_analysis();
hopt.debug = 0; hopt.usemex = false; hopt.amp_enc_method = 2; hopt.amp_log = true;
hopt.pdd_log = true; hopt.pdm_log = true; hopt.amp_order = 39; hopt.pdd_order = 12; hopt.pdm_order = 24;
P.hmpd = struct('usemex', false, 'amp_enc_method', 2, 'amp_log', true, 'amp_order', 39, ...
    'pdd_log', true, 'pdd_order', 12, 'pdm_log', true, 'pdm_order', 24, 'f0s', 'NULL (SRH inside hmpd_analysis)');
addpath(fullfile(golden_dir, 'rnglog'));
cleanup = onCleanup(@() rmpath(fullfile(golden_dir, 'rnglog')));
cvp_log_reset();
t0 = tic;
if ~(isfield(c, 'hmpd') && c.hmpd)
    S.hmpd = 'not run for this case (fixture size budget; see PROVENANCE.md)';
else
try
    [hf0, AE, PDM, PDD] = hmpd_analysis(x, fs, [], hopt);
    R.hmpd_f0s = hf0; R.hmpd_AE = AE; R.hmpd_PDM = PDM; R.hmpd_PDD = PDD;
    R.hmpd_u = CVP_LOG_U(:); R.hmpd_n = CVP_LOG_N(:);
    S.hmpd = 'ok';
catch e, S.hmpd = e.message; end
end
fprintf('hmpd %.1fs\n', toc(t0));

% 10. SE-VQ GCIs and MDQ, as MATLAB VAT composes them (trk_covarep_gci_se_vq / trk_covarep_mdq):
% no polarity flip; F0mean = median of the voiced SRH F0s of the unflipped signal; GCI = se_vq(x, fs, F0mean);
% LP residual lpcresidual(x, round(.025 fs), round(.005 fs), round(fs/1000)+2) as inside se_vq; MDQ per GCI.
% Stored: sevq_mdq (M x 2: GCI time [s, zero-based], mdq). The GCI times are its first column (no separate array).
% F0mean and the GCI count go to params. Cases with sevq_creak also run se_vq with the creak decisions
% of detect_creaky_voice held over each 10 ms frame (sevq_creak_gci); the other cases skip the step (size budget).
if isfield(c, 'sevq') && c.sevq
    try
        [f0r, vuvr] = pitch_srh(x_raw, fs, F0min, F0max, hop);
        vr = f0r > F0min & f0r < F0max & vuvr == 1;
        F0r = median(f0r(vr));
        if isnan(F0r), error('no voiced frames: F0mean is NaN'); end
        P.sevq_F0mean = F0r;
        gsv = se_vq(x_raw, fs, F0r);
        resv = lpcresidual(x_raw, round(0.025 * fs), round(0.005 * fs), round(fs / 1000) + 2);
        R.sevq_mdq = mdq(resv, fs, gsv(:));
        P.sevq_n_gci = numel(gsv);
        S.sevq = 'ok';
        if isfield(c, 'sevq_creak') && c.sevq_creak
            if ~isfield(R, 'creak_bin'), error('creak_bin missing'); end
            bnv = R.creak_bin; crv = zeros(N, 1); prev = 0;
            for kk = 1:size(bnv, 1)
                s1 = min(round(bnv(kk, 2)), N); crv(prev+1:s1) = bnv(kk, 1); prev = s1;
            end
            if prev < N, crv(prev+1:N) = bnv(end, 1); end
            gcr = se_vq(x_raw, fs, F0r, crv);
            R.sevq_creak_gci = gcr(:);
            P.sevq_creak_n_on = sum(crv == 1); P.sevq_creak_n_gci = numel(gcr);
            S.sevq_creak = 'ok';
        end
    catch e, S.sevq = e.message; end
else
    S.sevq = 'not run for this case (fixture size budget; see PROVENANCE.md)';
end

% write
names = fieldnames(R); shapes = struct();
for k = 1:numel(names)
    v = R.(names{k});
    v = double(full(v));
    if isreal(v)
        put(fullfile(d, [names{k} '.dat']), v); shapes.(names{k}) = size(v);
    else   % complex: separate real and imaginary parts
        put(fullfile(d, [names{k} '_re.dat']), real(v)); shapes.([names{k} '_re']) = size(v);
        put(fullfile(d, [names{k} '_im.dat']), imag(v)); shapes.([names{k} '_im']) = size(v);
    end
end
fid = fopen(fullfile(d, 'shapes.json'), 'w');
fprintf(fid, '%s\n', jsonencode(struct('matlab', version, 'shapes', shapes, 'status', S, 'params', P)));
fclose(fid);
for k = fieldnames(S)', fprintf('  %-10s %s\n', k{1}, strtok(S.(k{1}), newline)); end
end

function put(file, v)
fid = fopen(file, 'w', 'ieee-le'); assert(fid > 0, 'cannot open %s', file);
fwrite(fid, v, 'double'); fclose(fid);
end

function [R, S, ok, v] = step(R, S, key, fh)
ok = false; v = [];
try, v = fh(); S.(key) = 'ok'; ok = true;
catch e, S.(key) = e.message; end
end
