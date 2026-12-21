function dump_reference(smartiesDir, outDir)
% Export SMARTIES intermediate results as CSV files for validating the C++ port.
% Usage: dump_reference('C:\path\to\smarties', 'C:\path\to\output')
% Writes one folder per case (A, B, C); run time is about one minute.

if nargin < 1, smartiesDir = pwd; end
if nargin < 2, outDir = fullfile(pwd, 'smarties_reference'); end
for sub = {'Solve', 'LowLevel', 'HighLevel', 'Postprocessing', 'Utils', 'Materials'}
    addpath(fullfile(smartiesDir, sub{1}));
end
if ~exist(outDir, 'dir'), mkdir(outDir); end

lambdaAu = 650; epsMed = 1.33^2; epsP = epsAu(lambdaAu);
cases = struct( ...
    'name',   {'A', 'B', 'C'}, ...
    'a',      {1, 45, 10}, ...
    'c',      {10, 15, 50}, ...
    'k1',     {1, 2*pi/lambdaAu*sqrt(epsMed), 2*pi/lambdaAu*sqrt(epsMed)}, ...
    's',      {1.5+0.02i, sqrt(epsP)/sqrt(epsMed), sqrt(epsP)/sqrt(epsMed)}, ...
    'lambda', {2*pi, lambdaAu, lambdaAu}, ...
    'eps1',   {1, epsMed, epsMed}, ...
    'N',      {30, 40, 40}, ...
    'nNbTheta', {120, 120, 120});

for ic = 1:numel(cases)
    cs = cases(ic);
    d = fullfile(outDir, cs.name);
    if ~exist(d, 'dir'), mkdir(d); end
    fprintf('Case %s: a=%g c=%g k1=%g s=%g%+gi N=%d Nt=%d\n', cs.name, cs.a, cs.c, cs.k1, real(cs.s), imag(cs.s), cs.N, cs.nNbTheta);
    N = cs.N;
    eps2 = cs.eps1*cs.s^2;
    stk1s = struct('k1', cs.k1, 's', cs.s, 'bOutput', false);

    % Geometry and quadrature
    stGeometry = sphMakeGeometry(cs.nNbTheta, cs.a, cs.c);
    writeReal(fullfile(d, 'geometry.csv'), 'theta,wTheta,r,drdt', [stGeometry.theta, stGeometry.wTheta, stGeometry.r, stGeometry.drdt]);

    % Bessel-product size and P, Q, T, R matrices for all m
    NB = sphEstimateNB(N, stGeometry, stk1s);
    if NB < N, NB = N; end
    absmvec = (0:N).';
    CstPQa = sphCalculatePQ(N, absmvec, stGeometry, stk1s, NB);
    CstTRa = rvhGetTRfromPQ(CstPQa, true);

    % Low-level checks: angular functions and F+/x for the first three nodes
    stPT = vshPinmTaunm(N, stGeometry.theta);
    writeReal(fullfile(d, 'pinm.csv'), '', stPT.pinm);
    writeReal(fullfile(d, 'taunm.csv'), '', stPT.taunm);
    writeReal(fullfile(d, 'pn0.csv'), '', stPT.pn0);
    x3 = cs.k1*stGeometry.r(1:3);
    [Fpovx, rbchi, rbpsi] = sphGetFpovx(NB + 1, cs.s, x3);
    writeLong3(fullfile(d, 'fpovx.csv'), Fpovx);
    writeCplx(fullfile(d, 'rbchi.csv'), rbchi);
    writeCplx(fullfile(d, 'rbpsi.csv'), rbpsi);

    % Full matrices: T for all m, P, Q, R for selected m
    fT = fopen(fullfile(d, 'T_all_m.csv'), 'w');
    fprintf(fT, 'm,row,col,re,im\n');
    for im = 1:numel(CstTRa)
        [M, nvec] = rvhGetFullMatrix(CstTRa{im}, 'st4MT');
        dumpFull(fT, CstTRa{im}.st4MTeo.m, M);
    end
    fclose(fT);
    fS = fopen(fullfile(d, 'PQR_selected_m.csv'), 'w');
    fprintf(fS, 'matrix,m,row,col,re,im\n');
    for mm = unique([0, 1, 2, N])
        im = find(absmvec == mm);
        dumpFullNamed(fS, 'P', mm, rvhGetFullMatrix(CstPQa{im}, 'st4MP'));
        dumpFullNamed(fS, 'Q', mm, rvhGetFullMatrix(CstPQa{im}, 'st4MQ'));
        dumpFullNamed(fS, 'R', mm, rvhGetFullMatrix(CstTRa{im}, 'st4MR'));
    end
    fclose(fS);

    % Orientation-averaged cross-sections
    stCoa = rvhGetAverageCrossSections(cs.k1, CstTRa);
    sc = {'NB', NB; 'Cextoa', stCoa.Cext; 'Cscaoa', stCoa.Csca; 'Cabsoa', stCoa.Cabs; 'k1', cs.k1; 's', cs.s};

    % Fixed orientation (KxEz), field coefficients and cross-sections
    stIncPar = vshMakeIncidentParameters('KxEz', N);
    stAbcdnm = rvhGetFieldCoefficients(N, CstTRa, stIncPar);
    stC = pstGetCrossSections(cs.k1, stAbcdnm);
    sc = [sc; {'Cext', stC.Cext; 'Csca', stC.Csca; 'Cabs', stC.Cabs}];
    writeCplx(fullfile(d, 'field_coefficients.csv'), [stAbcdnm.anm; stAbcdnm.bnm; stAbcdnm.pnm; stAbcdnm.qnm; stAbcdnm.cnm; stAbcdnm.dnm].');

    % Surface field (case B, as ScriptSolveForSurfaceField)
    if strcmp(cs.name, 'B')
        stRes = pstMakeStructForField(stAbcdnm, N, cs.lambda, eps2, cs.eps1, stIncPar, cs.a, cs.c);
        stEsurf = pstSurfaceField(stRes, 360);
        sc = [sc; {'MLocAve', stEsurf.MLocAve; 'MLocPerpAve', stEsurf.MLocPerpAve; 'MLocParaAve', stEsurf.MLocParaAve; 'EAve', stEsurf.EAve; 'F0E4Ave', stEsurf.F0E4Ave; 'S', stEsurf.S}];
        Mphi = pstGetThetaDepFieldIntensity(stEsurf, [0, pi/4, pi/2]);
        writeReal(fullfile(d, 'surface_M_theta.csv'), 'theta,M_phi0,M_phi45,M_phi90', [stEsurf.theta(:), Mphi.']);
    end

    % Orientation-averaged scattering matrix (case A, as ScriptSolveForT)
    if strcmp(cs.name, 'A')
        stSM = pstScatteringMatrixOA(CstTRa, cs.lambda, stCoa.Csca, 181);
        writeReal(fullfile(d, 'scatmat_AllAB.csv'), 'n,alpha1,alpha2,alpha3,alpha4,beta1,beta2', stSM.AllAB);
        writeReal(fullfile(d, 'scatmat_AllF.csv'), 'theta_deg,F11,F22,F33,F44,F12,F34', stSM.AllF);
        sc = [sc; {'AsymP', stSM.AsymP; 'LMAX', stSM.LMAX}];
    end

    % Scalars
    fs = fopen(fullfile(d, 'scalars.csv'), 'w');
    fprintf(fs, 'name,re,im\n');
    for k = 1:size(sc, 1)
        fprintf(fs, '%s,%.17g,%.17g\n', sc{k, 1}, real(sc{k, 2}), imag(sc{k, 2}));
    end
    fclose(fs);
end
fid = fopen(fullfile(outDir, 'versions.txt'), 'w');
fprintf(fid, 'platform=%s\nversion=%s\ndate=%s\n', ifelse(exist('OCTAVE_VERSION', 'builtin') ~= 0, 'Octave', 'MATLAB'), version, datestr(now));
fclose(fid);
fprintf('Done: %s\n', outDir);
end

function writeReal(fname, header, A)
% Write a real matrix with 17 significant digits.
fid = fopen(fname, 'w');
if ~isempty(header), fprintf(fid, '%s\n', header); end
fmt = [repmat('%.17g,', 1, size(A, 2) - 1), '%.17g\n'];
fprintf(fid, fmt, real(A).');
fclose(fid);
end

function writeCplx(fname, A)
% Write a complex matrix as interleaved re,im columns.
B = zeros(size(A, 1), 2*size(A, 2));
B(:, 1:2:end) = real(A);
B(:, 2:2:end) = imag(A);
writeReal(fname, '', B);
end

function writeLong3(fname, A)
% Write a complex 3-D array in long format with 1-based indices.
fid = fopen(fname, 'w');
fprintf(fid, 'i,j,k,re,im\n');
[n1, n2, n3] = size(A);
for k = 1:n3
    for j = 1:n2
        for i = 1:n1
            fprintf(fid, '%d,%d,%d,%.17g,%.17g\n', i, j, k, real(A(i, j, k)), imag(A(i, j, k)));
        end
    end
end
fclose(fid);
end

function dumpFull(fid, m, M)
% Append a full matrix in long format (1-based row, col).
[r, c] = ndgrid(1:size(M, 1), 1:size(M, 2));
fprintf(fid, '%d,%d,%d,%.17g,%.17g\n', [m*ones(numel(M), 1), r(:), c(:), real(M(:)), imag(M(:))].');
end

function dumpFullNamed(fid, name, m, M)
% Append a named full matrix in long format (1-based row, col).
[r, c] = ndgrid(1:size(M, 1), 1:size(M, 2));
D = [m*ones(numel(M), 1), r(:), c(:), real(M(:)), imag(M(:))];
for k = 1:size(D, 1)
    fprintf(fid, '%s,%d,%d,%d,%.17g,%.17g\n', name, D(k, :));
end
end

function out = ifelse(cond, a, b)
% Inline conditional.
if cond, out = a; else, out = b; end
end
