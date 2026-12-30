% Journal repeat: 10,000 samples per carbon design and load, common random draws.
MODE = 'signed'; here = fileparts(mfilename('fullpath')); od = fullfile(here, ['out_' MODE '_ncamp']);
S = load(fullfile(od, 'spar_study.mat')); P = S.P; mats = {P.mat.name}; best = readtable(fullfile(od, 'best_robust.csv'));
nom = readtable(fullfile(od, 'best_nominal.csv'));
best.set = repmat("robust",height(best),1);
nom.set = repmat("nominal",height(nom),1);
best = [nom(:,best.Properties.VariableNames); best];
best = best(startsWith(string(best.material),"CFRP IM7/8552"),:);
assert(height(best)==4);
N = 10000; MC = table(); conv = table();
for k = 1:height(best)
  rng(1);  % common draws allow a paired comparison of the designs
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
  assert(all(isfinite(out),"all"));
  MC = [MC; table(best.set(k), N, string(best.material{k}), string(best.layup{k}), string(best.load{k}), best.OD_mm(k), best.t_mm(k), best.mass_g(k), viol, wc-wh, wc+wh, mean(fl(:,1)), mean(fl(:,2)), mean(fl(:,3)), mean(fl(:,4)), ...
        'VariableNames', {'design_set','N','material','layup','load','OD_mm','t_mm','mass_g','P_violation','P_lo95','P_hi95','P_defl','P_twist','P_strength','P_buckling'})]; %#ok<AGROW>
  fail = any(fl,2);
  for kN = [1000 2500 5000 7500 10000]
      nv = sum(fail(1:kN)); phat = nv/kN;
      wc = (nv + z^2/2)/(kN+z^2);
      wh = z*sqrt(nv*(kN-nv)/kN + z^2/4)/(kN+z^2);
      conv = [conv; table(best.set(k),string(best.load{k}),best.OD_mm(k),kN,nv,phat,max(0,wc-wh),min(1,wc+wh), ...
          'VariableNames',{'design_set','load','OD_mm','N','failures','P_violation','P_lo95','P_hi95'})]; %#ok<AGROW>
  end
  writematrix(out,fullfile(od,sprintf('samples_%s_%s.csv',best.set(k),string(best.load{k}))));
end
writetable(conv,fullfile(od,'convergence_10000.csv'));
writetable(MC, fullfile(od, 'montecarlo_robust.csv')); disp(MC);
