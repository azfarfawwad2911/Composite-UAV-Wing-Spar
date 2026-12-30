% Journal extension. Each sensitivity changes one input about an existing carbon design.
here=fileparts(mfilename("fullpath"));
od=fullfile(here,"out_signed_ncamp");
S=load(fullfile(od,"spar_study.mat"));
P=S.P;
B=readtable(fullfile(od,"best_nominal.csv"));
R=readtable(fullfile(od,"best_robust.csv"));
D=[B;R];
D=D(startsWith(string(D.material),"CFRP IM7/8552"),:);
[~,ix]=unique(D(:,["load","layup","OD_mm","t_mm"]),"rows","stable"); D=D(ix,:);
assert(height(D)==3,"Expected three unique carbon design/load combinations.");
O=table(); V=table();
for i=1:height(D)
 d=D(i,:); M=P.mat(strcmp({P.mat.name},d.material{1}));
 q=P; q.mat=M; q.ODs=d.OD_mm/1000; q.nply=d.nply;
 q.lay=P.lay(cellfun(@(a) strcmp(a.name,d.layup{1}),P.lay));
 assert(numel(q.lay)==1);
 nominal=runPoint(q,d.load{1});
 L=P.L; W=P.W; xp=0.30;  % signed load case in the baseline manuscript
 arm=(xp-0.25)*P.c; t0=P.qdyn*P.c^2*P.Cm;
 if strcmp(d.load{1},"uniform")
   w=@(x) (W/L)*ones(size(x));
 else
   w=@(x) 4*W/(pi*L).*sqrt(max(0,1-(x./L).^2));
 end
 def=integral(@(x) w(x).*x.^2.*(3*L-x),0,L)/(6*nominal.EI);
 qx=@(x) arm*w(x)+t0;
 tor=@(x) integral(qx,x,L);
 cuts=linspace(0,L,101); tv=arrayfun(tor,cuts);
 kk=find(tv(1:end-1).*tv(2:end)<0);
 peaks=[L reshape(arrayfun(@(j)fzero(tor,cuts(j:j+1)),kk),1,[])];
 rotation=@(x) (integral(@(s) qx(s).*s,0,x)+x*integral(qx,x,L))/nominal.GJ;
 twist=max(abs(arrayfun(rotation,peaks)))*180/pi;
 radii=[d.OD_mm/2000,(d.OD_mm/2-d.t_mm)/1000];
 wall=diff(fliplr(radii)); rm=mean(radii);
 I=pi/4*(radii(1)^4-radii(2)^4);
 n12=M.nu12; n21=n12*M.E2/M.E1;
 Q11=M.E1/(1-n12*n21); Q22=M.E2/(1-n12*n21); Q12=n12*Q22;
 c=cosd(15); s=sind(15); b=Q12+2*M.G12;
 A11=wall*(Q11*c^4+2*b*c^2*s^2+Q22*s^4);
 A22=wall*(Q11*s^4+2*b*c^2*s^2+Q22*c^4);
 A12=wall*((Q11+Q22-4*M.G12)*s^2*c^2+Q12*(s^4+c^4));
 D11=A11*wall^2/12; D22=A22*wall^2/12;
 root=integral(@(x) x.*w(x),0,L);
 Nx=root*radii(1)*wall/I;
 gamma=1-.731*(1-exp(-sqrt(rm/(D11*D22/(A11*A22))^.25)/29.8));
 buck=gamma*(2/rm)*sqrt(D11*(A22-A12^2/A11))/Nx;
 checks=[1000*def,twist,buck];
 ref=[nominal.dtip_mm,nominal.twist_deg,nominal.buckLF];
 rel=100*(checks-ref)./ref;
 assert(all(abs(rel)<.1),"Independent check exceeds 0.1%%.");
 V=[V;table(string(d.load{1}),d.OD_mm,checks(1),ref(1),rel(1),checks(2),ref(2),rel(2),checks(3),ref(3),rel(3),...
   'VariableNames',{'load','OD_mm','deflection_check_mm','deflection_model_mm','deflection_diff_pct','twist_check_deg','twist_model_deg','twist_diff_pct','buckling_check','buckling_model','buckling_diff_pct'})]; %#ok<AGROW>
 for j=["orientation_deg","ply_thickness","outer_diameter_mm","E1","E2","G12","lift","pitch_moment"]
  for sign=[-1,1]
   x=q;
   switch j
    case "orientation_deg", x.lay{1}.ang=x.lay{1}.ang+2*sign; v=2*sign;
    case "ply_thickness", v=.05*sign; x.mat.tply=x.mat.tply*(1+v);
    case "outer_diameter_mm", v=.5*sign; x.ODs=x.ODs+v/1000;
    case "E1", v=.05*sign; x.mat.E1=x.mat.E1*(1+v);
    case "E2", v=.05*sign; x.mat.E2=x.mat.E2*(1+v);
    case "G12", v=.05*sign; x.mat.G12=x.mat.G12*(1+v);
    case "lift", v=.10*sign; x.W=x.W*(1+v);
    case "pitch_moment", v=.10*sign; x.Cm=x.Cm*(1+v);
   end
   r=runPoint(x,d.load{1});
   O=[O;table(string(d.load{1}),d.OD_mm,j,v,r.dtip_mm,r.twist_deg,r.TsaiWu_SR,r.buckLF,r.mass_g,r.feasible,...
    'VariableNames',{'load','baseline_OD_mm','factor','change','deflection_mm','twist_deg','strength_ratio','buckling_factor','mass_g','feasible'})]; %#ok<AGROW>
  end
 end
end
writetable(V,fullfile(od,'independent_mechanics_checks.csv'));
writetable(O,fullfile(od,'design_sensitivity_checks.csv'));
disp(V);
function r=runPoint(q,loadcase)
r=spar_screen_fn(q);
r=r(strcmp(string(r.load),loadcase),:);
assert(height(r)==1,'One output expected for each design and load.');
end


