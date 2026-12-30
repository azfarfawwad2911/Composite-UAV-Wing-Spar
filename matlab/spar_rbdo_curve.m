% spar_rbdo_curve.m - lowest probability of breaking a limit at each CFRP mass level (OD 12-20 mm, 4-8 plies, up to 62 g),
% best [+-th]s layup (th <= 30 deg) per level, N = 2000 per design, same assumed scatter sets and rng(1) as spar_rbdo.m.
% Output: rbdo_curve.csv and fig_mass_reliability.png.
clear; here = fileparts(mfilename('fullpath'));
src = here;
S = load(fullfile(src, 'out_signed_ncamp', 'spar_study.mat')); P = S.P;
base = P.mat(startsWith({P.mat.name}, 'CFRP IM7'));
base.Xt = base.meanStr(1); base.Xc = base.meanStr(2); base.Yt = base.meanStr(3); base.Yc = base.meanStr(4); base.S = base.meanStr(5);
U = struct('E', 0.05, 'str', 0.10, 'tply', 0.03, 'ang_deg', 1.0, 'OD_mm', 0.05, 'W', 0.05, 'Cm', 0.10);
scen = {'material', struct('E',U.E,'str',U.str,'tply',0,'ang_deg',0,'OD_mm',0,'W',0,'Cm',0); 'all', U};
lays = P.lay(cellfun(@(x) ~isempty(regexp(x.name, '^\[\+-\d+\]s$', 'once')) && sscanf(x.name, '[+-%d]s') <= 30, P.lay));
lv = []; for OD = 12:20, for n = 4:8, lv = [lv; OD n pi/4*((OD/1e3)^2-(OD/1e3-2*n*base.tply)^2)*P.L*base.rho*1e3]; end, end %#ok<AGROW>
lv = sortrows(lv(lv(:,3) <= 62, :), 3); N = 2000; loads = {'elliptic','uniform'}; C = table();
for is = 1:2
  for il = 1:2
    for k = 1:size(lv, 1)
      best = [inf 0 0];
      for j = 1:numel(lays)
        [p, nv, ~, hi] = pviol(P, base, lays{j}, lv(k,1), lv(k,2), loads{il}, scen{is,2}, N);
        if p < best(1) || (p == best(1) && hi < best(3)), best = [p j hi]; nvb = nv; end
      end
      C = [C; table(string(scen{is,1}), string(loads{il}), lv(k,1), lv(k,2), lv(k,3), string(lays{best(2)}.name), N, nvb, best(1), best(3), ...
          'VariableNames', {'scatter','load','OD_mm','nply','mass_g','best_layup','N','fails','P_violation','P_hi95'})]; %#ok<AGROW>
    end
  end
end
writetable(C, fullfile(here, 'out_signed_ncamp', 'rbdo_curve.csv'));
f = figure('Visible','off','Units','centimeters','Position',[2 2 17 7]); tiledlayout(1, 2, 'TileSpacing', 'compact');
for il = 1:2
  nexttile; hold on; grid on; box on; set(gca, 'YScale', 'log');
  for is = 1:2
    c = C(C.load == loads{il} & C.scatter == scen{is,1}, :);
    y = max(c.P_violation, 1e-4); mk = {'-o','--s'};
    plot(c.mass_g, 100*y, mk{is}, 'LineWidth', 1.1, 'DisplayName', [scen{is,1} ' scatter']);
    z = c.fails == 0; plot(c.mass_g(z), 100*c.P_hi95(z), 'v', 'Color', [0.4 0.4 0.4], 'HandleVisibility', 'off');
  end
  yline(100*[0.05 0.01 0.001], ':', {'95 %','99 %','99.9 %'}, 'HandleVisibility', 'off', 'FontSize', 7);
  xlabel('Spar mass (g)'); ylabel('Samples breaking a limit (%)'); title(sprintf('(%c) %s lift', 'a'+il-1, loads{il}));
  ylim([1e-2 100]); legend('Location', 'northeast');
end
exportgraphics(f, fullfile(here, 'out_signed_ncamp', 'fig_mass_reliability.png'), 'Resolution', 300); close(f); disp(C);

function [p, nv, lo, hi] = pviol(P, base, lay, OD, n, load, u, N)   % as in spar_rbdo.m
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
    if isempty(r) || ~any(strcmp(r.Properties.VariableNames, 'load')), fl(s, :) = true; continue; end
    r = r(strcmp(r.load, load), :);
    fl(s, :) = [r.dtip_mm > P.dLim*1e3, r.twist_deg > P.phLim*180/pi, r.TsaiWu_SR < 1, r.buckLF < P.FoS];
  end
  fail = any(fl, 2); nv = sum(fail); p = nv/N; z = 1.96;
  wc = (nv + z^2/2)/(N + z^2); wh = z*sqrt(nv*(N-nv)/N + z^2/4)/(N + z^2); lo = max(0, wc-wh); hi = min(1, wc+wh);
end
