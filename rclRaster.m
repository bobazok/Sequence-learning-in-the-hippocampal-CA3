% pzm = [nzm x 2] matrix of mossy pattern ranges
% see patterns.m

nc = length(fircl);
if nc < 3
    fprintf("Failed to recall\n");
    return;
end
temp = sortrows(fircl,2);
%recallp = zeros(rclnt, nzp);
recallm = zeros(rclnt, nzm);
recallt = zeros(2, nzm);

for i = 2:nc
    prex = temp(i-1,2);
    xx = temp(i,2);
    tt = temp(i,1);
    if(xx~=prex)
        for iz=1:nzm
            p1=pzm(iz,1);  p2=pzm(iz,2);
            if (xx>=p1) && (xx<=p2)
                recallm(tt,iz) = recallm(tt,iz)+1;
            end
        end        
    end
end

%cumulative recall of M patterns
cumrecallm = cumsum(recallm);

clear temp;

%recall time of M patterns
s1max = max(cumrecallm);
s1min = recallm(1,:); 
for iz=1:nzm
    tt=1;
    while (cumrecallm(tt,iz)== s1min(iz)) && (tt<rclnt)
        tt=tt+1;
    end
    recallt(1,iz) = tt;
    while (cumrecallm(tt,iz)<s1max(iz)) && (tt<rclnt)
        tt=tt+1;
    end
    recallt(2,iz) = tt;
end

%nomalize cumrecallm
cumrecallm = cumrecallm/Nam;

%S1 and Sn
S1n = zeros(1, nzm);
for iz=1:nzm
    exkern = -1*ones(nzm,1);
    exkern(iz) = 1;
    temp = recallm(recallt(1,iz):recallt(2,iz),:)*exkern;
    S1n(iz) = sum(temp);
end
S1n(1) = S1n(1) + size(find(Jpp(:,1)==Gppmax),1);  %+sum(X0(1:Nam));
S1n; %this report the sum of valid - spurious firing during the recall window of each pattern
sum(S1n)/nzm/Nam;

%
S1 = zeros(rclnt,nzm); %valid firing
Sn = zeros(rclnt,nzm); %spurious firing

pret = fircl(1,1);
for i = 1:nc
    xx = fircl(i,2);  tt = fircl(i,1);
    for iz=1:nzm %nzm
        p1=pzm(iz,1);  p2=pzm(iz,2);
        if (xx>=p1) && (xx<=p2)
            S1(tt,iz) = S1(tt,iz)+1;
        elseif(xx<Ne)
            Sn(tt,iz) = Sn(tt,iz)+1;
        end
    end
end

%S2n = max(0, S1 - Sn);
S2n = max(0, S1);
%sum(S2n, 1); % output column sum

figure(13); clf
fig1 = subplot(3,1,1); 
plot(fig1, fircl(:,1)*dt,fircl(:,2),'.');
axis([0 rcltime 1 Nt]); 
set(fig1, 'Ydir', 'reverse');  %6423
datacursormode on
dcm = datacursormode(gcf);
set(dcm,'DisplayStyle','window')

%%
%{
clldx = 257;
vsample(vrcl, rcltime, [clldx, 351]);

tw = 0:dt:rcltime-dt;
fig3= subplot(3,1,3); cla(fig3); plot(fig3, tw, Isyn(clldx,:)); title('Isyn');
%frq;
%}

%%{
tseries = dt*(1:rclnt)';
fig2= subplot(3,1,2);
plot(fig2, tseries, cumrecallm(:,1)); axis([0 rcltime 0 1]);
hold on
for iz=2:nzm
    plot(fig2, tseries, cumrecallm(:,iz));
end

 fig3 = subplot(3,1,3);
 hold on
 tseries = dt*(1:rclnt)';
 for iz=1:nzm
     plot(fig3, tseries, S2n(:,iz)/Nam); %S1n = S1 - Sn
 end

%plot(fig3, vrec);  axis([0 time -80 80])
%plot(fig3, r0);  axis([0 time 0 1.2])
%}