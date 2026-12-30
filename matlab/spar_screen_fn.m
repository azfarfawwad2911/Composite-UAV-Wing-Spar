function T = spar_screen_fn(P)
% SPAR_SCREEN_FN  CLT screening of tubular UAV spars for one set of inputs P (see spar_study.m for the fields).
% Each design (material, layup, OD, wall) is checked for tip deflection, tip twist, ply-level Tsai-Wu at the root,
% local buckling in bending and first bending frequency, for uniform and elliptic lift.
% Buckling (NASA SP-8007-2020 Rev 2, Eqs. 62-63, layered orthotropic cylinders in bending):
%   classical axisymmetric line load  N_cr = (2/R) sqrt( D11 * (A11*A22 - A12^2)/A11 )   (reduces to E t^2/(R sqrt(3(1-nu^2))))
%   knock-down  gamma = 1 - 0.731 (1 - exp(-phi)),  phi = (1/29.8) sqrt( R / ( D11 D22 / (A11 A22) )^(1/4) )
%   load factor  LF = gamma * N_cr / Nx_root
% Aluminium uses the same formulas with isotropic A and D (phi then equals sqrt(R/t)/16, Eq. 15).
y = linspace(0, P.L, 2001);
W = P.W;
loads = {'uniform', W/P.L*ones(size(y)); 'elliptic', 4*W/(pi*P.L)*sqrt(max(0, 1-(y/P.L).^2))};
R = struct([]); k = 0;
for im = 1:numel(P.mat)
  M = P.mat(im);
  if M.iso, layset = {struct('name','isotropic','ang',0,'w',1)}; else, layset = P.lay; end
  for il = 1:numel(layset)
    Ly = layset{il};
    if isfield(M,'tply'), tply = M.tply; else, tply = P.tply; end      % per-material ply thickness (old inputs: P.tply)
    if M.iso || ~isfield(P,'nply'), tlist = P.ts; else, tlist = P.nply*tply; end
    for OD = P.ODs
      for t = tlist
        if t >= OD/4, continue; end
        n = round(t/tply);
        if M.iso
           stack = 0; zk = [-t/2 t/2];
        else
           [ok, stack] = buildStack(Ly, n, P.allowAntisym);
           if ~ok, continue; end
           zk = linspace(-t/2, t/2, n+1);
        end
        Ro = OD/2; Ri = Ro - t; Rm = (Ro+Ri)/2;
        A = pi*(Ro^2-Ri^2); I = pi/4*(Ro^4-Ri^4); J = 2*I; mass = M.rho*A*P.L;
        [Am, Dm] = ABD(M, stack, zk);
        a = inv(Am); Ex = 1/(t*a(1,1)); Gxy = 1/(t*a(3,3));
        EI = Ex*I; GJ = Gxy*J;
        Ncr = 2/Rm*sqrt(Dm(1,1)*(Am(1,1)*Am(2,2)-Am(1,2)^2)/Am(1,1));
        phi = sqrt(Rm/((Dm(1,1)*Dm(2,2)/(Am(1,1)*Am(2,2)))^(1/4)))/29.8;
        if ~isfield(P,'kdfMode'), P.kdfMode = 'rev2'; end
        switch P.kdfMode
          case 'rev2',      gam = 1 - 0.731*(1-exp(-phi));                 % SP-8007-2020 Rev 2, Eqs. 62-63
          case 'isotropic', gam = 1 - 0.731*(1-exp(-sqrt(Rm/t)/16));       % SP-8007 (1968) Eq. 9-10 with the wall thickness
          case 'fixed065',  gam = 0.65;                                      % conservative constant (SP-8007 Rev 2, stiffened shells)
          case 'none',      gam = 1;                                         % classical value, no knock-down
        end
        f1 = (1.875^2/(2*pi))*sqrt(EI/(M.rho*A*P.L^4));
        for ilo = 1:2
          w = loads{ilo,2};
          V  = abs(flip(cumtrapz(flip(y), flip(w))));                           % V(y) = int_y^L w
          Mb = abs(flip(cumtrapz(flip(y), flip(V))));                           % M(y) = int_y^L V
          % torque per unit span about the spar axis, nose-up positive (free-body diagram in the paper):
          % lift w acts at the aerodynamic centre x_ac = 0.25c; spar at x_s; arm (x_s - x_ac) > 0 when the spar is aft of the ac
          % -> lift gives w (x_s - x_ac) nose-up; the section moment q c^2 Cm (Cm < 0) is nose-down.
          if isfield(P,'xs'), xs = P.xs; elseif isfield(P,'torqueMode') && strcmp(P.torqueMode,'additive'), xs = 0.20; else, xs = 0.30; end
          tq = w*(xs - 0.25)*P.c + P.qdyn*P.c^2*P.Cm;          % P.Cm is negative
          Tq = flip(cumtrapz(flip(y), flip(tq))); Tq = -Tq;      % T(y) = integral from y to tip of t (signed)
          phi = cumtrapz(y, Tq/GJ);                              % twist distribution, root clamped (signed)
          dtip = trapz(y, cumtrapz(y, Mb/EI));
          phtip = max(abs(phi));                                 % largest twist along the span (equals the tip value when T does not change sign)
          Nx  = Mb(1)*Ro/I*t;                       % axial line load at the extreme fibre (smeared)
          Nxy = max(abs(Tq))/(2*pi*Rm^2) + V(1)/(pi*Rm);   % largest torque + root transverse shear, added at one point (conservative)
          if M.iso
             SR = M.Xt/(P.FoS*sqrt((Nx/t)^2 + 3*(Nxy/t)^2));
          else
             SR = min(plySR(M, Am, stack, P.FoS*[Nx;0;Nxy]), plySR(M, Am, stack, P.FoS*[-Nx;0;Nxy]));
          end
          LF = gam*Ncr/Nx;
          ok = dtip <= P.dLim && phtip <= P.phLim && SR >= 1 && LF >= P.FoS;
          k = k+1;
          R(k).material = M.name; R(k).layup = Ly.name; R(k).load = loads{ilo,1}; %#ok<*AGROW>
          R(k).OD_mm = OD*1e3; R(k).t_mm = t*1e3; R(k).nply = n; R(k).mass_g = mass*1e3;
          R(k).Ex_GPa = Ex/1e9; R(k).Gxy_GPa = Gxy/1e9; R(k).EI = EI; R(k).GJ = GJ;
          R(k).dtip_mm = dtip*1e3; R(k).twist_deg = phtip*180/pi; R(k).TsaiWu_SR = SR;
          R(k).gamma = gam; R(k).buckLF_classical = Ncr/Nx; R(k).buckLF = LF; R(k).f1_Hz = f1; R(k).feasible = ok;
        end
      end
    end
  end
end
T = struct2table(R);
end

function [ok, stack] = buildStack(Ly, n, allowAntisym)
% returns the ply angles from the outer surface inwards; symmetric and balanced unless allowAntisym (then n = 2 is allowed for +-th)
ok = false; stack = [];
if startsWith(Ly.name, '[+-'), th = Ly.ang(1);
  if th == 0, ok = mod(n,1)==0 && n >= 1; stack = zeros(1,n); return; end
  if mod(n,4) == 0
     half = repmat([th -th], 1, n/4); stack = [half fliplr(half)]; ok = true;
  elseif allowAntisym && n == 2
     stack = [th -th]; ok = true;
  end
  return
end
if strcmp(Ly.name, '[0/90]s')
  if mod(n,4)==0, half = repmat([0 90], 1, n/4); stack = [half fliplr(half)]; ok = true; end
  return
end
f0 = Ly.w(1); n0 = f0*n; n45 = n - n0;       % [0/+-45] family: +-45 outside, 0 inside
if abs(n0-round(n0)) < 1e-9 && mod(round(n0),2)==0 && mod(round(n45),4)==0
  half = [repmat([45 -45], 1, round(n45)/4), zeros(1, round(n0)/2)];
  stack = [half fliplr(half)]; ok = true;
end
end

function [A, D] = ABD(M, stack, zk)
Q = Qmat(M); A = zeros(3); D = zeros(3);
for i = 1:numel(stack)
  Qb = Qbar(Q, stack(i));
  A = A + Qb*(zk(i+1)-zk(i));
  D = D + Qb*(zk(i+1)^3-zk(i)^3)/3;
end
end

function Q = Qmat(M)
nu21 = M.nu12*M.E2/M.E1; d = 1 - M.nu12*nu21;
Q = [M.E1/d, M.nu12*M.E2/d, 0; M.nu12*M.E2/d, M.E2/d, 0; 0 0 M.G12];
end

function Qb = Qbar(Q, th)
c = cosd(th); s = sind(th);
Tm = [c^2 s^2 2*c*s; s^2 c^2 -2*c*s; -c*s c*s c^2-s^2];
Rr = diag([1 1 2]);
Qb = (Tm\Q)*Rr*Tm/Rr;
end

function SR = plySR(M, A, stack, N)
% Tsai-Wu strength ratio (F12 = -0.5 sqrt(F11 F22)) of the most loaded ply, membrane strains from N = A eps0
eps0 = A\N; SR = inf; Q = Qmat(M);
F1 = 1/M.Xt-1/M.Xc; F2 = 1/M.Yt-1/M.Yc; F11 = 1/(M.Xt*M.Xc); F22 = 1/(M.Yt*M.Yc); F66 = 1/M.S^2; F12 = -0.5*sqrt(F11*F22);
for th = unique(stack)
  c = cosd(th); s = sind(th);
  Tm = [c^2 s^2 2*c*s; s^2 c^2 -2*c*s; -c*s c*s c^2-s^2];
  s12 = Tm*(Qbar(Q, th)*eps0);
  a = F11*s12(1)^2 + F22*s12(2)^2 + F66*s12(3)^2 + 2*F12*s12(1)*s12(2);
  b = F1*s12(1) + F2*s12(2);
  SR = min(SR, (-b + sqrt(b^2 + 4*a))/(2*a));
end
end





