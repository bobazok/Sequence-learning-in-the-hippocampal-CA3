%%  Pattern.m:   connections btwn CA3-PCs (W matrix)

%connectivity matrx c = [cee, cei, cie, cii];
%cee = Npre/Nam;
%c = [cee, min(0.8,2*cee), min(0.8,2*cee), 0.6];  
%{
%c = [cee, 0.5, 0.1, 0.75]; %for Npc =1000
%c = [cee, 0.5, 2*cee, 0.6]; %for Npc =2000
%c = [cee, 2.5*cee, cee, 0.7];  %for Npc =3000
%cee = 2*cee, since LTP occurs only 70% of total connected synapses after training
%c = [cee, 0.25; 2*cee, 0.6]; %for recall
%}

Wee = rand(Ne,Ne); Wee = ceil(Wee + (c(1)-1));
for idx=1:Ne    
    Wee(idx,idx) = 0;
end

Wie = rand(Ni, Ne); Wie = ceil(Wie + (c(2)-1));
Wei = rand(Ne, Ni); Wei = ceil(Wei + (c(3)-1));
Wii = rand(Ni, Ni); Wii =  ceil(Wii + (c(4)-1));

%% MF input patterns 

Nzm = nzm + nzpf*(nzm-1);

TmfM = zeros(nzm, 1);  %center time of MF arrival to M subset 
TppM = zeros(nzm, 1);  %center time of PP arrival
TmfPF = zeros(nzpf*(nzm-1), 1);  %center time of MF arrival to place cells
%TppPF = zeros(nzpf*(nzm-1), 1);  %center time of MF arrival to place cells
Tmf = zeros(Nzm, 1); % TmfM + TmfPF
Tpp = zeros(Nzm, 1); % TmfM + TmfPF

for izm=1:nzm
    if izm ==1
        TmfM(izm) = 1 + Tmbgn;
        TppM(izm) = 1 + Tpbgn;
    else
	    TmfM(izm) = TmfM(izm-1) +  Tmi(izm-1);  %Tmi = interval btwn M subsets
	    TppM(izm) =  TppM(izm-1) + Tmi(izm-1);
    end
    if izm < nzm 
        ipf1 = 1 + nzpf*(izm-1);
        ipf2 = ipf1 + nzpf -1;
        TmfPF(ipf1) = TmfM(izm) + Tpf1sti;
        %TppPF(ipf1) = TmfM(izm) + Tpf1sti;
        for ipf = ipf1+1:ipf2
            TmfPF(ipf) = TmfPF(ipf-1) + Tpfinteri;
        end
    end
end

Zmcell = cell(nzm,1);
Zpcell = cell(nzm,1);
NppPF = 400; %Napf*5; % Napf and  NppPF = place cells receiving mf and pp inputs, respectively. 

cdx = 1;
k = 1;
for i = 1:nzm
	Zmcell{k} = (cdx:cdx+Nam-1)';
    Zpcell{k} = (1:Nt)';
    Tmf(k) = TmfM(i);
    Tpp(k) = TppM(i);
    cdx = cdx+Nam;
    k = k+1;
    if i < nzm
        j1 = 1 + nzpf*(i-1);
        j2 = j1 + nzpf - 1;
        for j = j1:j2
            Zmcell{k} = (cdx:cdx+Napf-1)';
            %Zpcell{k} = randi(Ne, NppPF, 1);
            Zpcell{k} = randi(Nt, NppPF, 1);
            Tmf(k) = TmfPF(j);
            Tpp(k) = TmfPF(j);
            cdx = cdx + Napf;
            k = k +1;
        end
    end
end

nVar = 5/dt;
Zmf = zeros(Nt, encnt); 

inmfM = min(mfinM(4), max(mfinM(3), floor(lognrnd(mfinM(1),mfinM(2),[Nam, nzm])))); %number of MF spike arrival to M subset
inmfPF = min(mfinPF(4), max(mfinPF(3), floor(lognrnd(mfinPF(1),mfinPF(2),[Napf, nzpf])))); %number of MF spike arrival to place cell

%% combine inmfM and inmfPF

inmf = cell(Nzm, 1);  % = inmfM + inmfPF

k = 1; j =1; izm = 1;
while k <= Nzm
    inmf{k} = inmfM(:,izm);
    izm = izm +1;
    k = k + 1;
    if k > Nzm
        break
    end
    j = 1;
    while j <= nzpf
        inmf{k} =  inmfPF(:,j);
        inpp{k} =  inmfPF(:,j);
        j = j+1;
        k = k +1;
    end
end

%% Construct Zmfpp as shown in figure(2) below
% note that Nzm = nzm + nzpf

for izm=1:Nzm
    Zon = Zmcell{izm};
    nZon = length(Zon);
    Ria = nZon/Ni;   
    for idx = 1:nZon
        inn = inmf{izm}(idx);
        tnoise = min(encnt, max(1, round(normrnd(Tmf(izm), nVar, [inn,1]))));
        for tdx = 1:inn
            tin = min(encnt, floor(tnoise(tdx)+(tdx-1)*Tisimf));
            cdx = Zon(idx);
            Zmf(cdx, tin) = 1; % to PC 
            Zmf(Ne+ randi(Ni), tin) = 1;   % to IN  
        end        
    end    
end

% mossy pattern ranges
pzm = zeros(nzm,2);
pzm(1,1) = 1; pzm(1,2) = Nam;
for zdx =2:nzm
    pzm(zdx,1) = pzm(zdx-1,2)+ nzpf*Napf +1;
    pzm(zdx,2) = min(Ne, pzm(zdx,1) + Nam-1 );    
end

%% PP input patterns

nVar = 5/dt;
Zpp = zeros(Nt,encnt);
inppM = min(ppinM(4), max(ppinM(3), floor(lognrnd(ppinM(1), ppinM(2),[Nt, nzm])))); %number of PP spike arrival
inppPF = min(ppinPF(4), max(ppinPF(3), floor(lognrnd(ppinPF(1),ppinPF(2),[NppPF, nzpf])))); %number of PP spike arrival to place cell

figure(10); clf; histogram(inppM); 

%% combine inppM and inppPF

inpp = cell(Nzm, 1); % = inmfM + inmfPF

k = 1; j =1; izm = 1;
while k <= Nzm
    inpp{k} = inppM(:,izm);
    izm = izm +1;
    k = k + 1;
    if k > Nzm
        break
    end
    j = 1;
    while j <= nzpf
        inpp{k} =  inppPF(:,j);
        j = j+1;
        k = k +1;
    end
end

%% Construct Zpp 

for izp=1:Nzm
    Zon = Zpcell{izp};
    nZon = length(Zon);
    for idx = 1:nZon
            inn = inpp{izp}(idx);
            tnoise = min(encnt, max(1, round(normrnd(Tpp(izp), nVar, [inn,1]))));
            for tdx = 1:inn
                tin = min(encnt, floor(tnoise(tdx)+(tdx-1)*Tisipp));
                Zpp(Zon(idx), tin) = 1; % to PC and IN
                %Zpp(Ne+ randi(Ni), tin) = 1;   % to IN  
            end
    end    
end    

%% plot

% Distribution of number of MF inputs to M and place cells
figure(1); clf; h1 = histogram(inmfM); hold on 
h2 = histogram(inmfPF); 
xlim([0,10]); dcm = datacursormode(gcf); set(dcm,'DisplayStyle','window')
legend('at tower', 'place fields');
xlabel("# of MF inputs"); ylabel("# of PCs");

%%{
ya = [1,Nt]; xa = [0, enctime]; 
Zmfpp = 8*Zmf + 3*Zpp;
figure(2); clf; image(xa, ya, Zmfpp, 'CdataMapping', 'scaled'); title('Input pattern (Zmfpp)'); ax = gca; gca.CLim = [0,8]; 
%colorbar;  caxis([0,3]); ylim([0 nam*nzm]);  
datacursormode on; dcm = datacursormode(gcf); set(dcm,'DisplayStyle','window')
xlabel("time (ms)"); ylabel("i.d. of neurons");
clear Zmfpp;
%}

NzdxMf = find(Zmf>0); %nonzero index
nNzdxMf = length(NzdxMf);
inMf = zeros(nNzdxMf, 2);

for i=1:nNzdxMf
    inT = fix((NzdxMf(i)/Nt))*dt;
    inC = mod(NzdxMf(i), Nt);
    inMf(i,:) = [inT, inC];
end

NzdxPp = find(Zpp>0); %nonzero index
nNzdxPp = length(NzdxPp);
inPp = zeros(nNzdxPp, 2);

for i=1:nNzdxPp
    inT = fix((NzdxPp(i)/Nt))*dt;
    inC = mod(NzdxPp(i), Nt);
    inPp(i,:) = [inT, inC];
end

%% plot input pattern
figure(23); clf;
plot(inPp(:,1), inPp(:,2), '.', inMf(:,1), inMf(:,2), '.');
fig = gcf; ax = fig.CurrentAxes;
ax.YDir = 'reverse';  axis([0 enctime 0 Nt]);
title('input pattern');
dcm = datacursormode(gcf); set(dcm,'DisplayStyle','window')
