% spar_study.m - Topic 2 driver: nominal screening, sensitivity studies, Pareto fronts and figures.
% Inputs and assumptions are all in P below. Outputs (csv, mat, png) go to this folder\out.
if ~exist('MODE','var'), MODE = 'signed'; end   % 'signed' (sign-consistent torque, nominal) or 'additive' (spar 0.05c ahead of the ac)
clearvars -except MODE; clc; here = fileparts(mfilename('fullpath')); od = fullfile(here, ['out_' MODE '_ncamp']); if ~isfolder(od), mkdir(od); end

%% nominal inputs
P.L = 1.0; P.W = 2*9.81*4/2;            % semi-span [m]; lift on one half wing at limit load [N] (2 kg UAV, n = 4)
P.c = 0.20; P.e = 0.05*P.c;             % chord [m] and ac-to-spar offset [m]  (assumptions)
P.qdyn = 0.5*1.225*20^2; P.Cm = -0.10;  % cruise dynamic pressure [Pa]; section Cm about ac (assumptions)
P.FoS = 1.5; P.dLim = 0.05; P.phLim = 1*pi/180; P.torqueMode = MODE;
P.ODs = (10:1:30)*1e-3; P.ts = (0.5:0.25:2.0)*1e-3; P.nply = 3:12; P.allowAntisym = false;   % P.ts: aluminium walls; composites use nply*tply
% CFRP: Hexcel IM7/8552, NCAMP CAM-RP-2009-015 Rev A (measured RTD means E1t, E2, G12, nu12; CPT 0.183 mm; density 1.57-1.58)
%       strengths: B-basis F1t 2323, F1c 1531, F12 88 MPa (NCP-RP-2013-015 via CMH-17); means F2t 64.1, F2c 285.7 MPa. See materials_database.md.
P.mat(1) = struct('name','CFRP IM7/8552','E1',162.1e9,'E2',8.96e9,'G12',4.69e9,'nu12',0.316,'rho',1575,'Xt',2323e6,'Xc',1531e6,'Yt',64.1e6,'Yc',285.7e6,'S',88e6,'iso',false,'tply',0.183e-3,'meanStr',[2501 1716 64.1 285.7 91]*1e6);   % meanStr: NCAMP RTD means, used for Monte Carlo scatter
% GFRP: Kaw Table 2.1 values, NOT verified (materials_database.md section 5); placeholder until the NCAMP S2/BT250E-6 report gives CPT and density
P.mat(2) = struct('name','GFRP E-glass (unverified)','E1',38.6e9,'E2',8.27e9,'G12',4.14e9,'nu12',0.26,'rho',1800,'Xt',1062e6,'Xc',610e6,'Yt',31e6,'Yc',118e6,'S',72e6,'iso',false,'tply',0.125e-3,'meanStr',[]);
P.mat(3) = struct('name','Al 6061-T6','E1',68.9e9,'E2',68.9e9,'G12',68.9e9/(2*1.33),'nu12',0.33,'rho',2700,'Xt',276e6,'Xc',276e6,'Yt',276e6,'Yc',276e6,'S',276e6/sqrt(3),'iso',true,'tply',NaN,'meanStr',[]);
P.lay = {};
for th = 0:5:45, P.lay{end+1} = struct('name', sprintf('[+-%d]s', th), 'ang', [th -th], 'w', [0.5 0.5]); end
for f0 = [0.25 0.5 0.75], P.lay{end+1} = struct('name', sprintf('[0/+-45] %d%% 0', round(100*f0)), 'ang', [0 45 -45], 'w', [f0 (1-f0)/2 (1-f0)/2]); end
P.lay{end+1} = struct('name', '[0/90]s', 'ang', [0 90], 'w', [0.5 0.5]);
mats = {P.mat.name};

%% 1) nominal run
T = spar_screen_fn(P); writetable(T, fullfile(od, 'designs_nominal.csv'));
best = bestPer(T, mats, P); writetable(best, fullfile(od, 'best_nominal.csv'));
fprintf('Nominal: %d designs, %d feasible\n', height(T), sum(T.feasible)); disp(best(:, {'material','layup','load','OD_mm','t_mm','mass_g','dtip_mm','twist_deg','TsaiWu_SR','buckLF','gamma','f1_Hz'}));

%% 2) cost of the twist limit and twist-limit sensitivity (elliptic lift)
tw = [0.5 0.75 1 1.5 2 3 inf]; S1 = [];
for k = 1:numel(tw)
  Q = P; Q.phLim = tw(k)*pi/180; Tk = applyLimits(T, Q);
  b = bestPer(Tk, mats, Q); b = b(strcmp(b.load,'elliptic'), :); b.twistLimit_deg = repmat(tw(k), height(b), 1); S1 = [S1; b]; %#ok<AGROW>
end
writetable(S1, fullfile(od, 'sens_twist_limit.csv'));

%% 3) Cm and offset e sensitivity (re-run, torque changes stresses and twist)
cms = [0.05 0.10 0.15]; es = [0.025 0.05 0.10]*P.c; S2 = [];
for a = cms
  for b = es
    Q = P; Q.Cm = -a; Q.e = b; Tk = spar_screen_fn(Q); bb = bestPer(Tk, mats, Q); bb = bb(strcmp(bb.load,'elliptic'), :);
    bb.Cm = repmat(a, height(bb), 1); bb.e_over_c = repmat(b/P.c, height(bb), 1); S2 = [S2; bb]; %#ok<AGROW>
  end
end
writetable(S2, fullfile(od, 'sens_Cm_e.csv'));

%% 4) wall-thickness bound: allow 0.25 and 0.375 mm walls (2-3 plies; antisymmetric [+th/-th] allowed only here)
Q = P; Q.nply = 1:12; Q.ts = (0.25:0.125:2.0)*1e-3; Q.allowAntisym = true; Tt = spar_screen_fn(Q);
bt = bestPer(Tt, mats, Q); writetable(bt, fullfile(od, 'best_thin_walls.csv'));

%% 5) Pareto fronts (elliptic lift): mass vs GJ and mass vs EI among designs that meet strength and buckling
E = T(strcmp(T.load,'elliptic') & T.TsaiWu_SR >= 1 & T.buckLF >= P.FoS, :);
writetable(E, fullfile(od, 'pareto_candidates.csv'));
save(fullfile(od, 'spar_study.mat'), 'P', 'T', 'best', 'S1', 'S2', 'Tt', 'bt', 'E');

%% figures
col = [0.00 0.45 0.74; 0.85 0.33 0.10; 0.47 0.47 0.47]; mk = {'o','s','^'};
f = figure('Visible','off','Units','centimeters','Position',[2 2 16 11]); hold on; grid on; box on;
for im = 1:3
  Ei = E(strcmp(E.material, mats{im}), :); [m, GJ] = paretoFront(Ei.mass_g, Ei.GJ);
  scatter(Ei.mass_g, Ei.GJ, 6, col(im,:), 'filled', 'MarkerFaceAlpha', 0.15, 'HandleVisibility', 'off');
  plot(m, GJ, ['-' mk{im}], 'Color', col(im,:), 'MarkerFaceColor', col(im,:), 'MarkerSize', 4, 'LineWidth', 1.2, 'DisplayName', mats{im});
end
set(gca, 'YScale', 'log'); xlabel('Spar mass (g)'); ylabel('Torsional stiffness GJ (N m^2)');
title('Pareto front: mass vs torsional stiffness (strength and buckling met)'); legend('Location','southeast'); xlim([0 200]);
exportgraphics(f, fullfile(od, 'fig_pareto_mass_GJ.png'), 'Resolution', 300); close(f);

f = figure('Visible','off','Units','centimeters','Position',[2 2 16 11]); hold on; grid on; box on;
for im = 1:3
  Ei = E(strcmp(E.material, mats{im}), :); [m, EI] = paretoFront(Ei.mass_g, Ei.EI);
  plot(m, EI, ['-' mk{im}], 'Color', col(im,:), 'MarkerFaceColor', col(im,:), 'MarkerSize', 4, 'LineWidth', 1.2, 'DisplayName', mats{im});
end
set(gca, 'YScale', 'log'); xlabel('Spar mass (g)'); ylabel('Bending stiffness EI (N m^2)'); legend('Location','southeast'); xlim([0 200]);
title('Pareto front: mass vs bending stiffness'); exportgraphics(f, fullfile(od, 'fig_pareto_mass_EI.png'), 'Resolution', 300); close(f);

f = figure('Visible','off','Units','centimeters','Position',[2 2 16 10]); hold on; grid on; box on;
for im = 1:3
  s = S1(strcmp(S1.material, mats{im}), :); x = s.twistLimit_deg; x(isinf(x)) = 4;
  plot(x, s.mass_g, ['-' mk{im}], 'Color', col(im,:), 'MarkerFaceColor', col(im,:), 'LineWidth', 1.2, 'DisplayName', mats{im});
end
xticks([0.5 0.75 1 1.5 2 3 4]); xticklabels({'0.5','0.75','1','1.5','2','3','none'});
xlabel('Tip twist limit (deg)'); ylabel('Minimum feasible mass (g)'); title('Cost of the twist limit (elliptic lift)'); legend('Location','northeast');
exportgraphics(f, fullfile(od, 'fig_twist_limit.png'), 'Resolution', 300); close(f);

% design map for CFRP: minimum mass over layups for each (OD, wall), feasible only
C = T(strcmp(T.material, mats{1}) & strcmp(T.load,'elliptic') & T.feasible, :);
tC = P.nply*P.mat(1).tply; [ODg, tg] = meshgrid(P.ODs*1e3, tC*1e3); Mg = nan(size(ODg)); Lg = strings(size(ODg));
for i = 1:numel(ODg)
  s = C(abs(C.OD_mm-ODg(i))<1e-9 & abs(C.t_mm-tg(i))<1e-9, :);
  if ~isempty(s), [Mg(i), j] = min(s.mass_g); Lg(i) = string(s.layup{j}); end
end
f = figure('Visible','off','Units','centimeters','Position',[2 2 16 11]);
imagesc(P.ODs*1e3, tC*1e3, Mg, 'AlphaData', ~isnan(Mg)); set(gca, 'Color', [0.85 0.85 0.85]);   % grey = no feasible layup
 set(gca,'YDir','normal'); colormap(parula); cb = colorbar; cb.Label.String = 'Mass of lightest feasible layup (g)';
xlabel('Outer diameter (mm)'); ylabel('Wall thickness (mm)'); 
hold on; [~, ib] = min(Mg(:)); plot(ODg(ib), tg(ib), 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'w'); text(ODg(ib)+0.4, tg(ib)+0.06, char(Lg(ib)), 'Color', 'w');
exportgraphics(f, fullfile(od, 'fig_design_map_CFRP.png'), 'Resolution', 300); close(f);
disp('done');

%% helpers
function Tk = applyLimits(T, Q)
Tk = T; Tk.feasible = T.dtip_mm <= Q.dLim*1e3 & T.twist_deg <= Q.phLim*180/pi & T.TsaiWu_SR >= 1 & T.buckLF >= Q.FoS;
end
function b = bestPer(T, mats, P) %#ok<INUSD>
b = table();
for lo = ["uniform" "elliptic"]
  for im = 1:numel(mats)
    S = T(T.feasible & strcmp(T.load, lo) & strcmp(T.material, mats{im}), :);
    if isempty(S), continue; end
    [~, i] = min(S.mass_g); b = [b; S(i,:)]; %#ok<AGROW>
  end
end
end
function [m, v] = paretoFront(mass, val)
[ms, o] = sort(mass); vs = val(o); keep = false(size(ms)); best = -inf;
for i = 1:numel(ms), if vs(i) > best, keep(i) = true; best = vs(i); end, end
m = ms(keep); v = vs(keep);
end

