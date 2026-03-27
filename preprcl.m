set(0, 'DefaultFigureWindowStyle', 'docked');
prm_ = readtable(filename);

rcltime = prm_{7,2};  cuetime = prm_{7,3}; rclnt = round(rcltime/dt);
TisippRcl = prm_{16,4}; TisippRcl = floor(TisippRcl/dt);
PPinRcl = prm_{17, 2:5};
mu= PPinRcl(1); sigma = PPinRcl(2); 
%m = exp(mu+sigma^2/2); var = exp(2*mu+sigma^2)*(exp(sigma^2)-1); PPinRcl_ = [m, var]; 

Ne = size(WJe, 2); Ni = size(WJi, 2);

%% rclZpp = PP input pattern for recall

%rndkey1 = rng;
rng(0);
%rndkey =  rng('default');

nVar = 5/dt; %nVar=round(nVar/5);
ntcue = cuetime/dt; % ms
Tcuepp = round(ntcue/10);
cueZpp = zeros(Nt, ntcue+ntids);
iZpcue = 1; %Zpp number for cue 

innppRcl = min(PPinRcl(4), max(PPinRcl(3), floor(lognrnd(mu, sigma,[Nt,1])))); %number of PP spike arrival

%rndkey2 = rng;
%rng(2);

for cdx = 1:Nt
    inn = innppRcl(cdx);
    tnoise = min(ntcue, max(1, round(normrnd(Tcuepp, nVar, [inn, 1]))));
    for tdx = 1:inn
        tin = floor(tnoise(tdx)+(tdx-1)*TisippRcl);        
        %cueZpp(cdx, round(normrnd(tin, nVar))) = Jpp(cdx, iZpcue); %*rclZp(cdx, iZpcue);
        if cdx <= Ne
            cueZpp(cdx, tin) = Jpp(cdx, iZpcue); %*rclZp(cdx, iZpcue);
        else
            cueZpp(cdx, tin) = Gppi;
        end
    end
end

%ZdsSum = sum(Zds, 2);

%% plot
%%{
ya = [1,Nt]; xa = [0, cuetime]; 
figure(12); clf; image(xa, ya, cueZpp, 'CdataMapping', 'scaled'); title('cueZpp');
colorbar; caxis([0,Gppmax]);
dcm = datacursormode(gcf); set(dcm,'DisplayStyle','window')
figure(10); clf; h1= histogram(inppM); hold on; h2 = histogram(innppRcl); xlim([0,20]);
legend("encoding", "recall");
xlabel("# of PP inputs"); ylabel("# of PCs");
%}