%************************************************
% Initialize matrix
%************************************************

% initialize vm -------------------------------------------
v = Vrest*ones(Nt, 1);    
venc = Vrest *ones(Nt,encnt);

if bLIF
    % rfpw = zeros(Nt,1); 
else
    uiz = biz.*v;
end

firings=[nan, nan]; %spike timings of PC

% stdp ----------------------------------------------------
stdpac = zeros(Ne, Dlye+1);
stdppa =  zeros(Ne, 1); %t_pp->t_firing;;
stdppb=  zeros(Ne, 1); %t_firing->t_pp;; 

% syn conductance --------------------------------------
gesum = zeros(Nt, 1); gisum = zeros(Nt, 1);
ge = zeros(Nt, Ne); gi = zeros(Nt, Ni);
%ge1 = zeros(Nt, Ne); ge2 = zeros(Nt, Ne);  % exc synaptic rise & decay component
%gi1 = zeros(Nt, Ni); gi2 = zeros(Nt, Ni); % inh synaptic rise & decay component
gmf = zeros(Nt,1);
gpp = zeros(Nt,1);

Isyn = zeros(Nt, encnt); %Isyn = zeros(Nt, 1); % synaptic current
Ids = zeros(Nt,1); % somatic current inj d/t dendritic spike
dvds = zeros(Nt,1);
Idsidx = ntids*ones(Ne,1); % idx on IdsTmplt
%dsrec = zeros(Nt, encnt);

bIE = zeros(Ne, 1);
IE = zeros(Ne, encnt);
%IErec = zeros(Ne, encnt);

%refractory period --------------------------------------
%rfpw = zeros(Nt,1); 
izp = 1; %6423

% initialize ions -------------------------------------------

ca = zeros(Ne, 1);
dca = zeros(Ne, 1);
zn = zeros(Ne, 1);  %intra Zn
dzn = zeros(Ne, 1); %intra Zn increase
bzn = zeros(Ne, 1); %1 if zn is present  in cleft
znrec =  zeros(Ne, encnt);
carec = zeros(Ne, encnt);
