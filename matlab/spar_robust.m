% spar_robust.m - (1) knock-down sensitivity, (2) material-property uncertainty: Monte Carlo on the nominal optima
% and a deterministic "design-value" screening (5th-percentile properties), (3) figures. Run after spar_study.m.
if ~exist('MODE','var'), MODE = 'signed'; end
clearvars -except MODE; here = fileparts(mfilename('fullpath')); od = fullfile(here, ['out_' MODE '_ncamp']);
S = load(fullfile(od, 'spar_study.mat')); P = S.P; mats = {P.mat.name};

%% 1) knock-down sensitivity: does the optimum or the buckling margin change?
modes = {'rev2','isotropic','fixed065','none'}; K = table();
for i = 1:numel(modes)
  Q = P; Q.kdfMode = modes{i}; T = spar_screen_fn(Q);
  for im = 1:3
    s = T(T.feasible & strcmp(T.load,'elliptic') & strcmp(T.material, mats{im}), :); [~, j] = min(s.mass_g); r = s(j, :);
    K = [K; table(string(modes{i}), string(mats{im}), string(r.layup), r.OD_mm, r.t_mm, r.mass_g, r.gamma, r.buckLF, ...
         'VariableNames', {'kdf','material','layup','OD_mm','t_mm','mass_g','gamma','buckLF'})]; %#ok<AGROW>
  end
end
writetable(K, fullfile(od, 'sens_knockdown.csv')); disp(K);
% where would buckling start to govern? smallest wall at which the nominal optimum layup/OD reaches LF = 1.5 (thin-wall run)
Tt = S.Tt; tb = Tt(strcmp(Tt.load,'elliptic') & Tt.buckLF < P.FoS, :);
fprintf('Thin-wall screening: %d of %d designs fail buckling (LF < 1.5); smallest LF = %.2f\n', height(tb), sum(strcmp(Tt.load,'elliptic')), min(Tt.buckLF(strcmp(Tt.load,'elliptic'))));

%% 2a) Monte Carlo on the three nominal optima (elliptic lift): COV 5 % on E1, E2, G12; 10 % on strengths; normal, independent
rng(1); N = 2000; best = S.best; MC = table();   % both load shapes
for k = 1:height(best)
  im = find(strcmp(mats, best.material{k})); base = P.mat(im);
  if isfield(base,'meanStr') && ~isempty(base.meanStr)   % scatter is applied about MEAN strengths, not B-basis (no double counting)
    base.Xt = base.meanStr(1); base.Xc = base.meanStr(2); base.Yt = base.meanStr(3); base.Yc = base.meanStr(4); base.S = base.meanStr(5);
  end
  out = zeros(N, 4);
  for n = 1:N
    m = base; f = 1 + 0.05*randn(1,3); g = 1 + 0.10*randn(1,5);
    m.E1 = base.E1*f(1); m.E2 = base.E2*f(2); m.G12 = base.G12*f(3);
    if base.iso, m.E2 = m.E1; m.G12 = m.E1/(2*(1+m.nu12)); end
    m.Xt = base.Xt*g(1); m.Xc = base.Xc*g(2); m.Yt = base.Yt*g(3); m.Yc = base.Yc*g(4); m.S = base.S*g(5);
    if base.iso, m.Xc = m.Xt; m.Yt = m.Xt; m.Yc = m.Xt; m.S = m.Xt/sqrt(3); end
    Q = P; Q.mat = m; Q.ODs = best.OD_mm(k)/1e3; Q.ts = best.t_mm(k)/1e3; Q.nply = best.nply(k);
    lay = Q.lay(cellfun(@(x) strcmp(x.name, best.layup{k}), Q.lay)); if ~isempty(lay), Q.lay = lay; end
    r = spar_screen_fn(Q); r = r(strcmp(r.load, best.load{k}) & strcmp(r.layup, best.layup{k}), :);
    out(n, :) = [r.dtip_mm, r.twist_deg, r.TsaiWu_SR, r.buckLF];
  end
  f_d = out(:,1) > P.dLim*1e3; f_t = out(:,2) > P.phLim*180/pi; f_s = out(:,3) < 1; f_b = out(:,4) < P.FoS;
  viol = mean(f_d | f_t | f_s | f_b);     % joint: fraction of samples that break at least one limit
  z = 1.96; nv = viol*N; wc = (nv + z^2/2)/(N + z^2); wh = z*sqrt(nv*(N-nv)/N + z^2/4)/(N + z^2);   % Wilson 95 % interval
  writematrix([out f_d f_t f_s f_b], fullfile(od, sprintf('mc_samples_%s_%s.csv', regexprep(best.material{k},'[^A-Za-z0-9]','_'), best.load{k})));
  fprintf('%s %s: joint %.4f | deflection %.4f | twist %.4f | strength %.4f | buckling %.4f (N = %d)\n', best.material{k}, best.load{k}, viol, mean(f_d), mean(f_t), mean(f_s), mean(f_b), N);
  MC = [MC; table(string(best.material{k}), string(best.layup{k}), best.OD_mm(k), best.t_mm(k), ...
        mean(out(:,1)), prctile(out(:,1), 95), mean(out(:,2)), prctile(out(:,2), 95), prctile(out(:,3), 5), prctile(out(:,4), 5), viol, wc-wh, wc+wh, string(best.load{k}), ...
        'VariableNames', {'material','layup','OD_mm','t_mm','dtip_mean','dtip_p95','twist_mean','twist_p95','SR_p05','LF_p05','P_violation','P_lo95','P_hi95','load'})]; %#ok<AGROW>
end
writetable(MC, fullfile(od, 'montecarlo_optima.csv')); disp(MC);

%% 2b) robust (design-value) screening: stiffness at mean - 1.645 sd (5th pct), strengths at mean - 1.645 sd
Q = P;
for im = 1:3
  Q.mat(im).E1 = P.mat(im).E1*(1-1.645*0.05); Q.mat(im).E2 = P.mat(im).E2*(1-1.645*0.05); Q.mat(im).G12 = P.mat(im).G12*(1-1.645*0.05);
  for fn = {'Xt','Xc','Yt','Yc','S'}, Q.mat(im).(fn{1}) = P.mat(im).(fn{1})*(1-1.645*0.10); end
end
TR = spar_screen_fn(Q); RB = table();
for im = 1:3
  for lo = ["elliptic" "uniform"]
    s = TR(TR.feasible & strcmp(TR.load,lo) & strcmp(TR.material, mats{im}), :); [~, j] = min(s.mass_g); RB = [RB; s(j,:)]; %#ok<AGROW>
  end
end
writetable(RB, fullfile(od, 'best_robust.csv')); disp(RB(:, {'material','load','layup','OD_mm','t_mm','mass_g','dtip_mm','twist_deg','TsaiWu_SR','buckLF'}));
%% 3) ply-thickness sensitivity (carbon): is the material ranking a minimum-gauge effect? 0.03 mm ~ continuous wall
PT = table();
for tp = [0.183 0.125 0.075 0.03]*1e-3
  Q = P; Q.mat = P.mat(1); Q.mat.tply = tp; Q.nply = 3:round(2.2e-3/tp); T3 = spar_screen_fn(Q);   % same rule as the main study: at least 3 plies
  for lo = ["elliptic" "uniform"]
    s = T3(T3.feasible & strcmp(T3.load, lo), :); [~, j] = min(s.mass_g);
    PT = [PT; table(tp*1e3, lo, string(s.layup{j}), s.OD_mm(j), s.t_mm(j), s.mass_g(j), s.twist_deg(j), 'VariableNames', {'tply_mm','load','layup','OD_mm','t_mm','mass_g','twist_deg'})]; %#ok<AGROW>
  end
end
writetable(PT, fullfile(od, 'sens_ply_thickness.csv')); disp(PT);
save(fullfile(od, 'spar_robust.mat'), 'K', 'MC', 'RB', 'PT');



