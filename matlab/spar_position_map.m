% spar_position_map.m - S-9: effect of spar position x_s/c (0.20-0.40) on the minimum-mass tube for each material and
% load shape. Torque per span t = w (x_s - 0.25) c + q c^2 Cm (nose-up positive). Non-dimensional root torque
% Lambda = T_root / (W c), with T_root = integral of t over the semi-span (W = half-wing lift). Also reports the mass
% without a twist limit (twist cost) and the active (smallest-margin) constraint of the optimum.
% Uses the inputs saved by spar_study.m (MODE = 'signed').
clear; here = fileparts(mfilename('fullpath')); od = fullfile(here, 'out_signed_ncamp');
S = load(fullfile(od, 'spar_study.mat')); P = rmfield(S.P, 'torqueMode'); mats = {P.mat.name};
xsv = 0.20:0.025:0.40; y = linspace(0, P.L, 2001);
R = table();
for xs = xsv
  Q = P; Q.xs = xs; T = spar_screen_fn(Q);
  for lo = ["elliptic" "uniform"]
    if lo == "elliptic", w = 4*P.W/(pi*P.L)*sqrt(max(0,1-(y/P.L).^2)); else, w = P.W/P.L*ones(size(y)); end
    t = w*(xs-0.25)*P.c + P.qdyn*P.c^2*P.Cm; Troot = trapz(y, t); Lam = Troot/(P.W*P.c);
    tr = sign(min(t)) ~= sign(max(t));                                  % torque per span changes sign along the span?
    for im = 1:3
      s = T(T.feasible & strcmp(T.load, lo) & strcmp(T.material, mats{im}), :); [~, j] = min(s.mass_g); b = s(j, :);
      u = T(strcmp(T.load, lo) & strcmp(T.material, mats{im}) & T.dtip_mm <= P.dLim*1e3 & T.TsaiWu_SR >= 1 & T.buckLF >= P.FoS, :);
      [~, k] = min(u.mass_g);
      marg = [1 - b.dtip_mm/(P.dLim*1e3), 1 - b.twist_deg/(P.phLim*180/pi), b.TsaiWu_SR - 1, b.buckLF/P.FoS - 1];
      names = ["deflection" "twist" "strength" "buckling"]; [~, ia] = min(marg);
      R = [R; table(xs, lo, Troot, Lam, tr, string(mats{im}), string(b.layup{1}), b.OD_mm, b.mass_g, u.mass_g(k), ...
           100*(b.mass_g/u.mass_g(k)-1), names(ia), marg(1), marg(2), 'VariableNames', {'xs','load','T_root_Nm','Lambda', ...
           'torque_reverses','material','layup','OD_mm','mass_g','mass_noTwistLimit_g','twist_cost_pct','active','margin_defl','margin_twist'})]; %#ok<AGROW>
    end
  end
end
writetable(R, fullfile(od, 'spar_position_map.csv')); disp(R(:, {'xs','load','Lambda','torque_reverses','material','layup','OD_mm','mass_g','twist_cost_pct','active'}));
% figure: mass and best ply angle against Lambda
col = [0 0.45 0.74; 0.85 0.33 0.1; 0.47 0.47 0.47]; mk = {'o','s','^'};
f = figure('Visible','off','Units','centimeters','Position',[2 2 17 8]);
for sp = 1:2
  subplot(1,2,sp); hold on; grid on; box on; lo = ["elliptic" "uniform"]; lo = lo(sp);
  for im = 1:3
    s = R(R.load == lo & R.material == mats{im}, :);
    plot(s.Lambda, s.mass_g, ['-' mk{im}], 'Color', col(im,:), 'MarkerFaceColor', col(im,:), 'DisplayName', mats{im});
    plot(s.Lambda, s.mass_noTwistLimit_g, ':', 'Color', col(im,:), 'HandleVisibility', 'off');
  end
  xlabel('\Lambda = T_{root}/(W c)'); ylabel('Minimum mass (g)'); title(sprintf('%s lift (dotted: no twist limit)', lo), 'FontSize', 8);
  if sp == 1, legend('Location','best','FontSize',7); end
end
exportgraphics(f, fullfile(od, 'fig_spar_position_map.png'), 'Resolution', 300); close(f);
