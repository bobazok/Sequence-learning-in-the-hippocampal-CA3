%************************************************
% Initialize matrix
%************************************************

%preprclneu;
preprcl;

%initialize vm -------------------------------------------
v = Vrest*ones(Nt, 1);    
vrcl = Vrest *ones(Nt,rclnt);    

if bLIF
    %rfpw = zeros(Nt,1);     
else
    uiz = biz.*v;
end

fircl=[nan, nan]; %spike timings of PC

%syn conductance --------------------------------------
gesum = zeros(Nt, 1); gisum = zeros(Nt, 1);
ge = zeros(Nt, Ne); gi = zeros(Nt, Ni);
gpp = zeros(Nt,1);

Isyn = zeros(Nt, rclnt); %Isyn = zeros(Nt, 1); % synaptic current

%{
%To store firing history of all PCs
X = zeros(Ntot,nt); % X(i,t) = 1, if ith PC fired at t.
X(:,1) = X0; %partial cue
firings = ones(length(fired) ,2);
firings(:,2) = fired;  %spike timings of PC
%}

%************************************************
% Recall Simulation Main
%************************************************

for t = 1:rclnt
    %% take care fired neurons 
    
    jf = find(v > 30); %just firing
        
    if ~isempty(jf) 
        nfire = length(jf);  
        % append the list of newly firing neurons to [firings]
        fircl = [fircl; t*ones(nfire,1), jf];  %for storing the whole firing history, X(justfired,t) = 1;       
        ejf = jf(jf < Ne+1);     ijf = jf(jf > Ne);
        v(ejf) = Vrete;      v(ijf) = Vreti;      
            
        if bLIF == 1
            %rfpw(ejf) = Rfpe;  rfpw(ijf) = Rfpi;                  
            dvth(jf) = dVth;
        else
            uiz(ejf)=uiz(ejf)+ude;     uiz(ijf)=uiz(ijf)+udi;
        end
    end   
            
    
    %%  consider synaptic delay ---------------------------
    
    pf = fircl(fircl(:,1)==t-Dlye,2); %pf = prevfired        
    epfdx = pf < Ne+1;
    epf = pf(epfdx);    %epf = exc_prevfired
        
    pf = fircl(fircl(:,1)==t-Dlyi,2);
    ipfdx = pf > Ne;
    ipf = pf(ipfdx);  %ipf = inh_prevfired            
    
    %%  update Gsyn: ge & gi;  ge' = -dke ge; gi' = -dki gi;
    
    %{
    % update Gsyn: ge & gi -----------------------------
    % alternative of gegi_kwj.m
    % ge = ge1 + ge2
    % ge1 = -A*exp(-t/rst); ge2 = A*exp(-t/dkt)
    %, where rst =rise tau, dkt = decay tau. 

    ge1 = ge1*(1-re1);  
    ge2 = ge2*(1-re2);
    ge1(:,epf)  = ge1(:,epf) - WJe(:,epf);  	
    ge2(:,epf) = ge2(:,epf) + WJe(:,epf);
    gesum(:,1) = sum(ge2,2) + sum(ge1, 2);  %row sum of ge1 and ge2

    ipf = ipf - Ne;
    gi1(1:Ne) = gi1(1:Ne)*(1-rei1); gi1(Ne+1:Nt) = gi1(Ne+1:Nt)*(1-rii1);
    gi2(1:Ne) = gi2(1:Ne)*(1-rei1); gi2(Ne+1:Nt) = gi2(Ne+1:Nt)*(1-rii1);    
    gi1(:,ipf)  = gi1(:,ipf) - WJi(:,ipf); 		
    gi2(:,ipf) = gi2(:,ipf) + WJi(:,ipf);
    gisum(:,1) = sum(gi2,2) + sum(gi1, 2);  %row sum of gi1 and gi2
    %}
    
   	ge = dke*ge;
    ge(:,epf) = ge(:,epf) + WJe(:,epf);
    gesum(:,1) = sum(ge,2);
    
    ipf = ipf - Ne;
	gi = dki*gi;
    gi(:, ipf) = gi(:, ipf) + WJi(:, ipf);
    gisum(:,1) = sum(gi,2); 

    % gpp = pp input = zeros(Nt,1) ------------------- 
    gpp(:,1) = gpp(:,1)*dkpp;
    
        
    if t<=ntcue
        gpp(:,1) = gpp(:,1) + cueZpp(:,t);
    end
    
    
    %% calc vm
    if bLIF == 1    
        Isyn(:,t) = (gesum + gpp + Go).*(v-Ere) + gisum.*(v-Eri); % nS*mV = pA    
        v = v - Km.*((v - Vleak) + Rm.* Isyn(:,t)); % + dvds;  % GOhm*pA = mV     
    else % izh
        Isyn(:,t) = cminv.*((gesum + gpp).*(v-Ere) + gisum.*(v-Eri)); % nS*mV = pA 
        v=v+dthalf*((0.04*v+5).*v+140 -uiz -Isyn(:,t));
        v=v+dthalf*((0.04*v+5).*v+140 -uiz -Isyn(:,t));
        uiz=uiz+dt*aiz.*(biz.*v-uiz); 
    end    
	
    %% take care impending fire
    if bLIF == 1 
        dvth = dvth.*dkrfp; 
        v(v > (Vth+dvth) ) = 35;
    else
        v(v > Vth) = 35;
    end
    
	vrcl(:,t) = v;
       
end

showRcl;
rclRaster;