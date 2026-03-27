clear
set(0, 'DefaultFigureWindowStyle', 'docked');

readprm;
prepenc;
initenc;

%%
%************************************************
% Encoding Simulation Main
%************************************************

tic

for t = 2:encnt      
    % read izp from t and TppM (=Tmidpp) 
    tdiff = Tmi;  %Tp =Tm = interval btwn episodes
    for idx=1:nzm
        newdiff = abs(t-TppM(idx));
        if tdiff > newdiff
            tdiff = newdiff;
            izp = idx;
        end
    end 
    
    %% take care fired neurons 
     
    jf = find(v > 30); %just firing
        
    %if ~isempty(jf) 
        nfire = length(jf);  
        % append the list of newly firing neurons to [firings]
        firings = [firings; t*ones(nfire,1), jf];  %for storing the whole firing history, X(justfired,t) = 1;       
        ejf = jf(jf < Ne+1);     ijf = jf(jf > Ne);
        v(ejf) = Vrete;      v(ijf) = Vreti;      
            
        if bLIF == 1
            dvth(jf) = dVth;
        else
            uiz(ejf)=uiz(ejf)+ude;     uiz(ijf)=uiz(ijf)+udi;
        end
        
        % ion conc
        dca(ejf) = 1;
    %end   

    dzn = bzn.*(tmf<TmfZn);    
    bzn(dzn==1) = 0; % bzn = 0 (zn in cleft disappear) if dzn ==1
    ca = ca + dca;    zn = zn + dzn;   
    
    %% A/C STDP 
    
    stdpac = circshift(stdpac, [0 -1]); %left-shift of columns 
    stdpac(:,Dlye+1) = dsac*stdpac(:,Dlye); %exponential decay of stdp 
    stdpac(ejf,Dlye+1) = Adwac; %reset stdp of fired neurons     
    
    dsw = zeros(Ne, Ne); %reset of dsw (= delta of synaptic weight)
    
    % STDP forward: ejf as a post -----------------------------
    nejf = length(ejf);
    if nejf > 0 %isempty(ejf) 
        for idx=1:nejf
            dsw(ejf(idx),:) = stdpac(:,1)'; %forward synapse pre->ejf
        end        
    end 
           
    % consider synaptic delay ---------------------------
    pf = firings(firings(:,1)==t-Dlye,2); %pf = prevfired        
    epfdx = pf < Ne+1;
    epf = pf(epfdx);    %epf = exc_prevfired
        
    pf = firings(firings(:,1)==t-Dlyi,2);
    ipfdx = pf > Ne;
    ipf = pf(ipfdx);  %ipf = inh_prevfired            
        
    % STDP reverse: epf as a pre (epf AP just arrived)-------
    nepf = length(epf);    
    if nepf > 0 %isempty(ejf) 
        for idx=1:nepf
           dsw(:,epf(idx)) =  dsw(:,epf(idx))+stdpac(:,end); %reverse synapse epf->pre; Note that end = Dlye+1
        end
    end
        
    dsw = 1 + dsw*nRepeat;
    
    Jee = min(Jee.*dsw, Gacmax);     
    WJee = Jee.*Wee;     
    WJe = [WJee; WJie];   
        
    % update Gsyn (ge & gi)  
        
   	ge = dke*ge;
    ge(:,epf) = ge(:,epf) + WJe(:,epf)*AchFactor; 
    gesum(:,1) = sum(ge,2); % row sum of ge
    
    ipf = ipf - Ne;
	gi = dki*gi;
    gi(:, ipf) = gi(:, ipf) + WJi(:, ipf);
    gisum(:,1) = sum(gi,2); %gi = row sum of gi1
     
    %% PP synapse stdp ----------------------------------
    
    %decay of stdp
    stdppa = stdppa*dsppa; %stdp pp -> firing
    stdppb = stdppb*dsppb; %stdp firing -> pp

    if ~isempty(ejf)
        Jpp(ejf,izp) = Jpp(ejf,izp).*(stdppa(ejf)+1);
        stdppb(ejf) = Bdwpp;      
    end
    
    ZppOn = find(Zpp(:,t));
    ZeppOn = find(Zpp(1:Ne,t));
    ZippOn = find(Zpp(Ne+1:Nt,t));
    
    if ~isempty(ZeppOn)
        Jpp(ZeppOn,izp) = Jpp(ZeppOn,izp).*(stdppb(ZeppOn)+1);
        stdppa(ZeppOn) = Adwpp;
    end
    
    Jpp = min(Gppmax, Jpp);
    
    %% update Gsyn (gmf and gpp)
    
    % gmf = mf input = zeros(Nt,1) ------------------- 
    gmf = gmf*dkmf;
    ZmfeOn = find(Zmf(1:Ne,t) == 1);
    ZmfiOn = find(Zmf(Ne+1:Nt,t) == 1)+Ne;
    gmf(ZmfeOn) = gmf(ZmfeOn) + Gmfe;
    gmf(ZmfiOn) = gmf(ZmfiOn) + Gmfi;
    
    bzn(ZmfeOn) = 1;
    tmf(ZmfeOn) = 0;    
    
    gpp = gpp*dkpp;
    gpp(ZeppOn) = gpp(ZeppOn) + Jpp(ZeppOn,izp);
    gpp(ZippOn) = gpp(ZippOn) + Gppi; 
        
    
     %% D-spike current    
     % d-spike occurs if PP input arrives and IE>0.3
    Ids =  zeros(Nt,1);         %dvds = zeros(Nt,1);
    preT = max(1, t-150);  % D spike occurs when more than 2 pp inputs arrive within 60 ms     
    ZdsOn = find((IE(:,t-1)>0.5).*Zpp(1:Ne,t).*(sum(Zpp(1:Ne, preT:t), 2)>2).*(Idsidx>Rfrds));  % ZdsOn = ZppOn(IE(ZppOn, t)>0.5); 
    Idsidx(ZdsOn) = 1;
     % dt should not be larger than tauds1(=0.1). To circumvent it, I repeat Ids calculations by ndtds times (= dt/dtds)     
    for tdx=1:ndtds  
         Idsidx = min(Idsidx+1, ntids);
         Ids(1:Ne,1) = Ids(1:Ne,1) + IdsTmplt(Idsidx);  %Ids = IdsTmplt(Idsidx);     % Ids = somatic current inj d/t dendritic spike 
         % dvds = dvds + dtds*Ids/cm;
    end
    Ids = Ids/ndtds;
    % dsrec(:,t) = Ids; %dvds;
    
    %% calc vm
    if bLIF == 1
        Isyn(:,t) = (gesum + gmf + gpp + Go).*(v-Ere) + gisum.*(v-Eri) - Ids; % nS*mV = pA    
        v = v - Km.*((v - Vleak) + Rm.* Isyn(:,t)); % + dvds;  % GOhm*pA = mV     
    else % izh
        %{
            dv/dt [mV/ms]= Gs[nS] dE[mV] / Cm[pF] = [A/F] = [V/s] = [mV/ms]
            Since Cm [pF] = Tm [ms] Gm [nS], 
            dv/dt [mV/ms] = (Gs/Gm) dE(mV) / Tm (ms)
            For izh, Cm is equivalent to Tm, and cminv = 1/Tm = 0.01
        %}        
        Isyn(:,t) = cminv.*((gesum + gmf + gpp).*(v-Ere) + gisum.*(v-Eri)-Ids); % nS*mV / pF = pA/pF = V/s = mV/ms    
        v=v+dthalf*(((0.04*v+5).*v+140-uiz)- Isyn(:,t));
        v=v+dthalf*(((0.04*v+5).*v+140-uiz)- Isyn(:,t));
        uiz=uiz+dt*aiz.*(biz.*v-uiz);     
        %v = max(Vmin, v); %to suppress rebound AP firing by inh inputs
    end    
    
    %% take care impending fire
    if bLIF == 1 
        dvth = dvth.*dkrfp; 
        v(v > (Vth+dvth) ) = 35;
    else
        v(v > Vth) = 35;
    end    
    
	venc(:,t) = v;
    
    %% update IE & ions
    
    bIE(((ca>CaTh1).*(zn>ZnTh))==1) = 1;
    bIE(((ca>CaTh2).*(zn<ZnTh))==1) = 0;
    
    cIEdx = find(bIE==1);
    dIEdx = find(bIE==0);
    
   IE(cIEdx,t) = IE(cIEdx,t-1)*dincIE_ + dincIE; 
   IE(dIEdx,t) = IE(dIEdx,t-1)*dkIE; 
    
    ca = ca*dkca;
    zn = zn*dkzn;
    tmf = tmf + 1;    
    
    dca(:) = 0;
    dzn(:) = 0; 
    
    carec(:, t) = ca;
    znrec(:, t) = zn;    %IErec(:,t) = IE;
    
end

toc
beep;

WJee_ = WJee;

homeo;
%or Rwmax=1/1.4; homeo2
%% display
Jpp = min(Gppmax, Jpp); %Jpp = max(0, Jpp);
if app ~= 1
    JPP_ = zeros(Ne, nzm);
    for zpdx=1:nzm    
        Zon = Zpcell{zpdx,1};
        JPP_(Zon,zpdx) = Jpp(Zon, zpdx);
    end
    Jpp = JPP_;
    clear JPP_;
end
figure(5); clf; image(Jpp, 'CdataMapping', 'scaled'); colorbar; caxis([0,Gppmax]); title('Jpp'); %ylim([0 Nam*nzm])

showWJ  %fig6
showEnc %fig3,4
ya = [1,Ne]; xa = [0, enctime];
figure(7); clf; image(xa, ya, carec, 'CdataMapping', 'scaled');  title('Ca'); 
    colorbar; dcm = datacursormode(gcf); set(dcm,'DisplayStyle','window')
    xlabel("time (ms)"); ylabel("i.d. of neurons");
figure(8); clf; image(xa, ya, znrec, 'CdataMapping', 'scaled');  title('Zn'); 
    colorbar;dcm = datacursormode(gcf); set(dcm,'DisplayStyle','window')
    xlabel("time (ms)"); ylabel("i.d. of neurons");
figure(9); clf; image(xa, ya, IE, 'CdataMapping', 'scaled'); title('IE'); 
    colorbar; dcm = datacursormode(gcf); set(dcm,'DisplayStyle','window')
    xlabel("time (ms)"); ylabel("i.d. of neurons");