% spar_mc_robust.m - Monte Carlo (same sampling as spar_robust.m section 2a: COV 5 % stiffness, 10 % strength about NCAMP means,
% N = 2000, rng(1)) on the robust (design-value) optima in best_robust.csv, and a tie check at the nominal optima.
% shortcut: copies the sampling loop of spar_robust.m; if that loop changes, change this one too.
MODE = 'signed'; here = fileparts(mfilename('fullpath')); od = fullfile(here, ['out_' MODE '_ncamp']);
S = load(fullfile(od, 'spar_study.mat')); P = S.P; mats = {P.mat.name}; best = readtable(fullfile(od, 'best_robust.csv'));
rng(1); N = 2000; MC = table();
for k = 1:height(best)
  im = find(strcmp(mats, best.material{k})); base = P.mat(im);
  if ~isempty(base.meanStr), base.Xt = base.meanStr(1); base.Xc = base.meanStr(2); base.Yt = base.meanStr(3); base.Yc = base.meanStr(4); base.S = base.meanStr(5); end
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
  fl = [out(:,1) > P.dLim*1e3, out(:,2) > P.phLim*180/pi, out(:,3) < 1, out(:,4) < P.FoS]; viol = mean(any(fl, 2));
  z = 1.96; nv = viol*N; wc = (nv + z^2/2)/(N + z^2); wh = z*sqrt(nv*(N-nv)/N + z^2/4)/(N + z^2);
  MC = [MC; table(string(best.material{k}), string(best.layup{k}), string(best.load{k}), best.OD_mm(k), best.t_mm(k), best.mass_g(k), viol, wc-wh, wc+wh, mean(fl(:,1)), mean(fl(:,2)), mean(fl(:,3)), mean(fl(:,4)), ...
        'VariableNames', {'material','layup','load','OD_mm','t_mm','mass_g','P_violation','P_lo95','P_hi95','P_defl','P_twist','P_strength','P_buckling'})]; %#ok<AGROW>
end
writetable(MC, fullfile(od, 'montecarlo_robust.csv')); disp(MC);
% ties: feasible designs within 0.01 g of each nominal optimum
B = S.best; Ti = table();
for k = 1:height(B)
  s = S.T(S.T.feasible & strcmp(S.T.material, B.material{k}) & strcmp(S.T.load, B.load{k}) & abs(S.T.mass_g - B.mass_g(k)) < 0.01, :);
  Ti = [Ti; s(:, {'material','load','layup','OD_mm','t_mm','mass_g','twist_deg','dtip_mm','TsaiWu_SR','buckLF'})]; %#ok<AGROW>
end
writetable(Ti, fullfile(od, 'ties_at_optimum.csv')); disp(Ti);
