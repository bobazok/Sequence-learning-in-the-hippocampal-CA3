%readprm;

%%  A/C synaptic weight matrix

WJii =  Gii*Wii;
WJei = Gei*Wei; 
WJie = Gie*Wie; 

%initialize WJee -------------------------------------------
Jee = Gacb*rand(Ne,Ne);
WJee = Wee.*Jee;
Sw0 = ceil(mean(sum(Wee*Gacb, 2)));
Sw1 = ceil(mean(sum(Wee*Gacb, 1)));

WJe = [WJee; WJie]; WJi= [WJei; WJii];
%clear WJee; clear WJii; clear WJei; clear WJie;

Jpp = Gpp*ones(Ne,nzm); %matrix of PP synaptic weight, 6423

%% Memmesheimer's nonlinear dendrite
IdsTmplt = zeros(ntids,1); % somatic current inj d/t dendritic spike

for t = 1:ntids
		if t > tauDS
			IdsTmplt(t,1) = Hds * (t - tauDS) * (- Ads * exp(- (t - tauDS) / tauds1) + Bds * exp(- (t - tauDS) / tauds2) - Cds * exp(- (t - tauDS) / tauds3));
		else
			IdsTmplt(t,1) = 0;
		end
end
IdsTmplt(ntids) = 0;

%% initialize arena
%initenc;