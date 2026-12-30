% spar_rbdo.m - minimum CFRP (IM7/8552) spar mass for target reliabilities, with material,
% manufacturing and load scatter (all scatter values are ASSUMPTIONS, listed in U below).
% Screens [+-th]s layups at each (OD, nply) mass level in ascending mass with N1 samples,
% confirms the best layup with N2 samples (common random draws, rng(1)), Wilson 95 % intervals.
% Output: rbdo_selected.csv (one row per load and target), rbdo_screen.csv (all screened designs).
clear; here = fileparts(mfilename('fullpath'));
src = here;
S = load(fullfile(src, 'out_signed_ncamp', 'spar_study.mat')); P = S.P;
im = find(startsWith({P.mat.name}, 'CFRP IM7')); base = P.mat(im);
base.Xt = base.meanStr(1); base.Xc = base.meanStr(2); base.Yt = base.meanStr(3); base.Yc = base.meanStr(4); base.S = base.meanStr(5);
U = struct('E', 0.05, 'str', 0.10, 'tply', 0.03, 'ang_deg', 1.0, 'OD_mm', 0.05, 'W', 0.05, 'Cm', 0.10);   % assumed scatter (COV or SD)
scen = {'material', struct('E',U.E,'str',U.str,'tply',0,'ang_deg',0,'OD_mm',0,'W',0,'Cm',0); 'all', U};
lays = P.lay(cellfun(@(x) ~isempty(regexp(x.name, '^\[\+-\d+\]s$', 'once')), P.lay));   % [+-th]s family
lays = lays(cellfun(@(x) sscanf(x.name, '[+-%d]s') <= 30, lays));
targets = [0.95 0.99 0.999]; loads = {'elliptic', 'uniform'}; N1 = 1000; N2 = 10000;
lv = []; for OD = 12:20, for n = 4:8, lv = [lv; OD n pi/4*((OD/1e3)^2-(OD/1e3-2*n*base.tply)^2)*P.L*base.rho*1e3]; end, end %#ok<AGROW>
lv = sortrows(lv, 3);
SCR = table(); SEL = table();
for is = 1:size(scen, 1)
  u = scen{is, 2};
  for il = 1:2
    for tg = targets
      done = false;
      for k = 1:size(lv, 1)
        best = [];
        for j = 1:numel(lays)
          [p1, nv1] = pviol(P, base, lays{j}, lv(k,1), lv(k,2), loads{il}, u, N1);
          SCR = [SCR; table(string(scen{is,1}), string(loads{il}), tg, lv(k,1), lv(k,2), lv(k,3), string(lays{j}.name), N1, nv1, p1, ...
                 'VariableNames', {'scatter','load','target','OD_mm','nply','mass_g','layup','N','fails','P_violation'})]; %#ok<AGROW>
          if isempty(best) || p1 < best(1), best = [p1 j]; end
        end
        if best(1) > 1 - tg, continue; end
        [p2, nv2, lo, hi, pc] = pviol(P, base, lays{best(2)}, lv(k,1), lv(k,2), loads{il}, u, N2);
        if p2 <= 1 - tg
          SEL = [SEL; table(string(scen{is,1}), string(loads{il}), tg, lv(k,1), lv(k,2), lv(k,3), string(lays{best(2)}.name), N2, nv2, p2, lo, hi, pc(1), pc(2), pc(3), pc(4), ...
                 'VariableNames', {'scatter','load','target','OD_mm','nply','mass_g','layup','N','fails','P_violation','P_lo95','P_hi95','P_defl','P_twist','P_strength','P_buckling'})]; %#ok<AGROW>
          fprintf('%s %s R=%.3f -> OD %d, %d plies, %.1f g, %s, P=%.4f\n', scen{is,1}, loads{il}, tg, lv(k,1), lv(k,2), lv(k,3), lays{best(2)}.name, p2);
          done = true; break
        end
      end
      if ~done, fprintf('%s %s R=%.3f: no design up to OD 20 mm, 8 plies\n', scen{is,1}, loads{il}, tg); end
    end
  end
end
writetable(SEL, fullfile(here, 'out_signed_ncamp', 'rbdo_selected.csv')); writetable(SCR, fullfile(here, 'out_signed_ncamp', 'rbdo_screen.csv')); disp(SEL);

function [p, nv, lo, hi, pc] = pviol(P, base, lay, OD, n, load, u, N)
  rng(1); fl = false(N, 4);
  for s = 1:N
    m = base; f = 1 + u.E*randn(1,3); g = 1 + u.str*randn(1,5);
    m.E1 = base.E1*f(1); m.E2 = base.E2*f(2); m.G12 = base.G12*f(3);
    m.Xt = base.Xt*g(1); m.Xc = base.Xc*g(2); m.Yt = base.Yt*g(3); m.Yc = base.Yc*g(4); m.S = base.S*g(5);
    m.tply = base.tply*(1 + u.tply*randn);
    L2 = lay; L2.ang = lay.ang + u.ang_deg*randn;
    Q = P; Q.mat = m; Q.lay = {L2}; Q.nply = n; Q.ODs = (OD + u.OD_mm*randn)/1e3;
    Q.W = P.W*(1 + u.W*randn); Q.Cm = P.Cm*(1 + u.Cm*randn);
    r = spar_screen_fn(Q);
    if isempty(r) || ~any(strcmp(r.Properties.VariableNames, 'load')), fl(s, :) = true; continue; end   % stack not buildable: count as failed
    r = r(strcmp(r.load, load), :);
    fl(s, :) = [r.dtip_mm > P.dLim*1e3, r.twist_deg > P.phLim*180/pi, r.TsaiWu_SR < 1, r.buckLF < P.FoS];
  end
  fail = any(fl, 2); nv = sum(fail); p = nv/N; z = 1.96;
  wc = (nv + z^2/2)/(N + z^2); wh = z*sqrt(nv*(N-nv)/N + z^2/4)/(N + z^2); lo = max(0, wc-wh); hi = min(1, wc+wh); pc = mean(fl, 1);
end
