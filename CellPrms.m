%% AP parameters

if bLIF
    Rm = [1/Gme*ones(Ne,1); 1/Gmi*ones(Ni,1)]; % in GOhm
    Km = [dt/Cme*Gme*ones(Ne,1); dt/Cmi*Gmi*ones(Ni,1)];  %nS/pF = (1/ms); rate const for I_leak = dt/taum; taum =  cm/Gm
    
    %to prevent spurious firing iVth should be low
    Go = 0; %-(Veq-Vleak)/Veq/Rm;
    
    %refractory period in ms
    dkrfp = 1 - [dt/Rfpe*ones(Ne,1); dt/Rfpi*ones(Ni,1)];
    
    Vth = [Vthe*ones(Ne,1);Vthi*ones(Ni,1)];
    dvth = zeros(Nt, 1);
    
else % Izhs param
    %cminv = 1/Cmi;
    cminv =  [1/Cme*ones(Ne,1); 1/Cmi*ones(Ni,1)];
    ae = izhe(1); be = izhe(2); Vrete = izhe(3); ude = izhe(4);
    ai = izhi(1); bi = izhi(2); Vreti = izhi(3); udi = izhi(4);
    aiz= [ae*ones(Ne,1); ai*ones(Ni,1)];
    biz = [be*ones(Ne,1); bi*ones(Ni,1)];
    Vth = [Vthe*ones(Ne,1);Vthi*ones(Ni,1)];
end

%% synapse parameters
% Table 1 of Bartos (2002) reported that IPSC from basket cells to CA3-PC chr'd by 1) 2080 rise time = 0.3 ms; 2) decay tau = 3.3 ms; Ggaba = 5 nS/200umsq.  

dkmf = 1-dt/taumf;
dkpp = 1-dt/taupp;

dke = 1-dt/taue;
dki = 1-dt/taui;  

Dlye = ceil(Dlye/dt);
Dlyi = ceil(Dlyi/dt); 


%% Time parameters (Unit: ms)

dthalf = dt/2;
encnt = round(enctime/dt); 

dincIE = dt/TincIE;     dincIE_ = 1-dincIE;
dkIE = 1-dt/TdkIE;
