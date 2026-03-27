clear;
set(0, 'DefaultFigureWindowStyle', 'docked');

global filename dt enctime nzm c Ne Ni rcltime Gme Gmi taue taui Rfpe Rfpi Ere Eri Vrest Vthe Vthi dVth

prm_ = readtable(filename);   %xlsread(filename);

idx = 1;
% LIF model vs BS izh vs RS izh model
bLIF = prm_{idx, 2}; bBS = prm_{idx, 3}; bRS = prm_{idx, 4};  idx=idx+1; 

%% time

dt = prm_{idx, 2}; enctime = prm_{idx, 3}; nzm = prm_{idx, 4}; nzpf = prm_{idx, 5};  idx=idx+1; 
% nzm = # of M subsets
% nzpf = # of place fields between Ms

% start time of MF/PP inputs
mstart = prm_{idx, 2};  pstart = prm_{idx, 3}; idx=idx+1;
Tmbgn = round(mstart/dt);  Tpbgn = round(pstart/dt);

% interval of Mf/PP pattern inputs
Tm = prm_{idx, 2:nzm}; Tmi = round(Tm/dt);  idx=idx+1;
Tpf1st = prm_{idx, 2}; Tpf1sti = round(Tpf1st/dt);  
Tpfinter = prm_{idx, 3}; Tpfinteri = round(Tpfinter/dt);  
idx=idx+1;

% tau of IE inc & decay
TincIE = prm_{idx, 2};  TdkIE = prm_{idx, 3}; idx=idx+1; 

% recall simulation time; cue input duration
rcltime =  prm_{idx, 2}; cuetime = prm_{idx, 3}; idx=idx+1;
rclnt = round(rcltime/dt);

idx=idx+1;

%% patterns

% Ne, Ne, # of PC innervating one PC per a M subset
Ne = prm_{idx, 2};  Ni = prm_{idx, 3}; Npre = prm_{idx, 4};  idx=idx+1;
Nt = Ne + Ni;  

% am = Nam/Ne; app = Nap/Ne; m5pf = M/Pf size ratio
am = prm_{idx, 2};  app = prm_{idx, 3}; m5pf = prm_{idx, 4}; idx=idx+1;
Nam = round(Ne*am);  % size of M subsets
Napf = round(m5pf*Nam); % size of Pf subsets

% To prevent overflowing of PF in the inter-M interval , it needs to calc a limit of nzpf 
nzpf_max = (Ne-nzm*Ne*am)/Napf/(nzm-1);
nzpf = floor(min(nzpf, nzpf_max));
%Ria = Nam/Ni; 

% connectivity = [cee, cie, cei, cii]
c = prm_{idx, 2:5};  idx=idx+1; 

%innmf or innpp (mean, var, min, max)
mfinM = prm_{idx, 2:5}; idx=idx+1;
mu= mfinM(1); sigma = mfinM(2);
m = exp(mu+sigma^2/2); var = exp(2*mu+sigma^2)*(exp(sigma^2)-1);
mfinM_ = [m, var];

mfinPF = prm_{idx, 2:5}; idx=idx+1; %mfinPF = [0.2, 0.3, 1, 2];
mu= mfinPF(1); sigma = mfinPF(2);
m = exp(mu+sigma^2/2); var = exp(2*mu+sigma^2)*(exp(sigma^2)-1);
mfinPF_ = [m, var];

ppinM = prm_{idx, 2:5}; idx=idx+1; %PPin
mu= ppinM(1); sigma = ppinM(2);
m = exp(mu+sigma^2/2); var = exp(2*mu+sigma^2)*(exp(sigma^2)-1);
ppinM_ = [m, var];

ppinPF = prm_{idx, 2:5}; idx=idx+1; %mfinPF = [0.2, 0.3, 1, 2];
mu= ppinPF(1); sigma = ppinPF(2);
m = exp(mu+sigma^2/2); var = exp(2*mu+sigma^2)*(exp(sigma^2)-1);
ppinPF_ = [m, var];

%spike intervals
Tisimf = prm_{idx, 2}; Tisipp=prm_{idx, 3}; TisippRcl = prm_{idx, 4}; idx=idx+1;
Tisimf = floor(Tisimf/dt); Tisipp = floor(Tisipp/dt); TisippRcl = floor(TisippRcl/dt);

PPinRcl = prm_{idx, 2:5}; idx=idx+1;
mu= PPinRcl(1); sigma = PPinRcl(2);
m = exp(mu+sigma^2/2); var = exp(2*mu+sigma^2)*(exp(sigma^2)-1);
PPinRcl_ = [m, var]; 
%m = PPinRcl(1);  var = PPinRcl(2); PPinRcl(1) = log(m*m/sqrt(var+m*m)); PPinRcl(2) = sqrt(log(var/(m*m+1))); PPinRcl = real(PPinRcl);
idx=idx+1;

%% CellPrms

prm = prm_(idx, 2:5); idx=idx+1;
Cme = prm.v1; Gme= prm.v2; Cmi = prm.v3; Gmi = prm.v4;
Vleak= prm_{idx, 2}; dVth = prm_{idx, 3}; Vrest= prm_{idx, 4}; Vmin = prm_{idx, 5}; idx=idx+1;

if bLIF
    Vthe= prm_{idx, 2}; Vthi= prm_{idx, 3}; idx=idx+1;
    Vrete= prm_{idx, 2}; Vreti= prm_{idx, 3}; idx=idx+1;
else
    Vthe= prm_{idx, 4}; Vthi= prm_{idx, 5}; idx=idx+1;
    Vrete= prm_{idx, 4}; Vreti= prm_{idx, 5}; idx=idx+1;    
end

Rfpe= prm_{idx, 2}; Rfpi= prm_{idx, 3}; idx=idx+1;
izheRS = prm_{idx, 2:5}; idx=idx+1;
izheBS= prm_{idx, 2:5}; idx=idx+1;
if bRS
    izhe = izheRS;
else
    izhe = izheBS;
end
izhi= prm_{idx, 2:5}; idx=idx+1;
idx=idx+1;

%% synapse

Ere= prm_{idx, 2}; Eri= prm_{idx, 3}; idx=idx+1;
taumf= prm_{idx, 2}; taupp= prm_{idx, 3}; taue= prm_{idx, 4}; taui= prm_{idx, 5}; idx=idx+1;
Dlye= prm_{idx, 2}; Dlyi= prm_{idx, 3}; idx=idx+1;
%High Ach reduces AC-EPSC to 50% of control (not 30% but 50% in Vogt & Regehr, 2001)
Gacb= prm_{idx, 2}; Gacmax= prm_{idx, 3}; AchFactor = prm_{idx, 4};  idx=idx+1;
Gie= prm_{idx, 2}; Gei= prm_{idx, 3}; Gii= prm_{idx, 4}; idx=idx+1;
Gmfe= prm_{idx, 2}; Gmfi= prm_{idx, 3}; idx=idx+1;
Gpp= prm_{idx, 2}; Gppmax= prm_{idx, 3}; Gppi= prm_{idx, 4}; idx=idx+1;
idx=idx+1;

%% eibal
%Homeo_ = 1/ (1 + am* (Gacmax/Gacb-1));
%jee_ = Npre*Gacmax*Homeo_*taue;
jee = Npre*Gacmax*taue*.85;
jie = Ne*am*c(2)*Gie*taue;
jei = Ni*c(3)*Gei*taui;
jii = Ni*c(4)*Gii*taui;
eibal = [jee, jie, jei, jii]
%eibal_ = [jee_, jie, jei, jii]

%% STDP

%tau of stdp at AC syn = 15 ms
tauac= prm_{idx, 2}; idx=idx+1; tauac = ceil(tauac/dt); dsac = (1-1/tauac);
Adwac= prm_{idx, 2}; Bdwac= prm_{idx, 3}; idx=idx+1;
nRepeat= prm_{idx, 2}; idx=idx+1;

%tau of PP stdp
tauppa= prm_{idx, 2}; tauppb= prm_{idx, 3}; idx=idx+1;
tauppa = ceil(tauppa/dt);  dsppa = (1-1/tauppa);
tauppb = ceil(tauppb/dt); dsppb = (1-1/tauppb);

Adwpp= prm_{idx, 2}; Bdwpp= prm_{idx, 3}; idx=idx+1;
Rwmax = prm_{idx, 2}; idx=idx+1;
Rwmax = 1/Rwmax; %homeostat plasticity

idx=idx+1;
 
%% d spike

% time
dtds= prm_{idx, 2}; tend_ids= prm_{idx, 3}; 
ntids = round(tend_ids/dtds);  ndtds = round(dt/dtds); idx=idx+1;

% amplitude
Hds_LIF= prm_{idx, 2}; Hds_Izh= prm_{idx, 3}; idx=idx+1;
if bLIF
    Hds = Hds_LIF;
else
    Hds = Hds_Izh;
end
Hds = Hds*dtds;

Ads= prm_{idx, 2}; Bds= prm_{idx, 3}; Cds= prm_{idx, 4}; idx=idx+1;

tauds1= prm_{idx, 2}; tauds2= prm_{idx, 3}; tauds3= prm_{idx, 4}; idx=idx+1;
tauds1 = round(tauds1/dtds); tauds2 = round(tauds2/dtds); tauds3 = round(tauds3/dtds);

%dealy btwn d-spike and Ids injection; 
tauDS= prm_{idx, 2}; tauDS = round(tauDS/dtds); 

%refractory period of d-spike
Rfrds= prm_{idx, 3}; Rfrds = round(Rfrds/dtds); idx=idx+1;
%Note that E-S coupling is most favorable when tauDS is colse to the peak of pp-EPSP (=c.a.3~5 ms)

idx=idx+1;
 
%% ion params
CaTh1= prm_{idx, 2}; CaTh2= prm_{idx, 3}; ZnTh= prm_{idx, 4}; idx=idx+1;

% Zn inc only if firing occurs within Tmf after MF input arrival
TmfZn= prm_{idx, 2}; TmfZn = TmfZn/dt;    idx=idx+1;
tmf = 1000*ones(Ne, 1); % count time after prev MF input arrival

%
dkca= prm_{idx, 2}; dkzn= prm_{idx, 3}; idx=idx+1;
dkca = 1 - dt/dkca; dkzn = 1 - dt/dkzn;


%% conversion
CellPrms;
patterns;

