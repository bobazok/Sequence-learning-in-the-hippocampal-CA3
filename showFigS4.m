load('FigureS4.mat');
set(0, 'DefaultFigureWindowStyle', 'normal');

%% Figure S4A (initial WJ)
%Jee_ = Gacb*rand(Ne,Ne);  WJee_ = Wee.*Jee_;
%WJb = [WJee_, WJei; WJie, WJii]; figure(106); clf; imagesc(WJb); axis tight equal; caxis([0, 1]);
WJb = [Wee*Gacb, WJei; WJie, WJii]; figure(106); clf; imagesc(WJb); axis tight equal; clim([0, 1]);
title('connectivity map');
xlabel("presyn cell id");  ylabel("postsyn cell id");

%% Figure S4B  (Histogram of MF input nr. )

figure(11); clf; g1= histogram(inmfM);  hold on
g2= histogram(inmfPF); xlim([0,20]); 
dcm = datacursormode(gcf); set(dcm,'DisplayStyle','window')
set(gcf, 'Position', [1500, 100, 210, 250]);
legend('reward area', 'place fields')

%% calc mean nr of MF and PP inputs

fprintf("mean Nr of MF to an M = %1.2f\n", mean(inmfM, 'all'));
fprintf("mean Nr of PP to an M = %1.2f\n", mean(inppM, 'all'));
if nzpf > 0
    fprintf("mean Nr of MF to a PF = %1.2f\n", mean(inmfPF, 'all'));
    fprintf("mean Nr of PP to a PF = %1.2f\n", mean(inppPF, 'all'));
end

%% Figure S4B (Histogram of PP input nr.)

figure(12); clf; h1= histogram(inppM); hold on; h2 = histogram(innppRcl); xlim([0,20]);
set(gcf, 'Position', [ 1400        100         210       250]);
legend('encoding', 'recall');

%% Figure S4Ca (input patterns)
%showinput; %fig23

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

figure(23); clf;
plot(inPp(:,1), inPp(:,2), '.', inMf(:,1), inMf(:,2), '.');
fig = gcf; ax = fig.CurrentAxes;
ax.YDir = 'reverse';  axis([0 enctime 0 Nt]);
set(gcf, 'Position', [1500         250        500         741]);
title('input patterns');
xlabel("time (ms)"); ylabel("i.d. of neurons");
%dcm = datacursormode(gcf); set(dcm,'DisplayStyle','window')

%% Figure S4Cb (Rastor plot of PC firng during encoding)

%showEnc;
figure(3); clf; plot(firings(:,1)*dt, firings(:,2), '.');
fig = gcf; 
ax = fig.CurrentAxes;
ax.YDir = 'reverse';  axis([0 enctime 0 Nt]);
%datacursormode on; dcm = datacursormode(gcf); set(dcm,'DisplayStyle','window')
title("Rastor plot during encoding");
xlabel("time (ms)"); ylabel("i.d. of neurons");
set(gcf, 'Position', [1500         250        500         741]);

%% Figure S4D (A/C syn wt after training)

%showWJ
figure(6); %datacursormode
clf
imagesc(WJee); 
axis tight equal; colorbar; clim([0, 1.2])
%caxis([0,Gacmax/3])
title('WJee')
xlabel("presyn cell id");  ylabel("postsyn cell id");
    
%datacursormode on; dcm = datacursormode(gcf); set(dcm,'DisplayStyle','window')

%% Ca, Zn, IE vs time during encoding 
%{
ya = [1,Ne]; xa = [0, enctime];
figure(7); clf; imagesc(xa, ya, carec);  title('Ca'); 
    colorbar; dcm = datacursormode(gcf); set(dcm,'DisplayStyle','window');
    set(gcf, 'Position', [ 1285         300         444         738]);
    xlabel("time (ms)"); ylabel("i.d. of neurons");
figure(8); clf; imagesc(xa, ya, znrec);  title('Zn'); 
    colorbar;dcm = datacursormode(gcf); set(dcm,'DisplayStyle','window')
    set(gcf, 'Position', [1521         300         444         735]);
    xlabel("time (ms)"); ylabel("i.d. of neurons");
figure(9); clf; imagesc(xa, ya, IE); title('IE'); 
    colorbar; %dcm = datacursormode(gcf); set(dcm,'DisplayStyle','window')
    set(gcf, 'Position', [1500    300      448         628]);       
    xlabel("time (ms)"); ylabel("i.d. of neurons");
%}    
%% Figure 7B (Ca,  Zn and IE transients of cell id 59) 
%{
% [M1star_dx, ~] = find(firings(:, 1)>1000 & firings(:, 2) < 200);
% M1star = firings(M1star_dx, 2);
% cellidx = M1star(1); 
% xtenc = dt*(1:encnt)'; 

cellidx = 78;
xtenc = dt*(1:encnt)'; 

figure(209); clf; 
yyaxis left; plot(xtenc,carec(cellidx,:)); ylabel("[Ca2+]"); hold on
plot(xtenc,IE(cellidx,:));
yyaxis right; plot(xtenc,znrec(cellidx,:)); ylabel("[Zn2+]");
legend('Ca', 'IE', 'Zn');
set(gcf, 'Position', [1500         758         409         136]);
xlabel('time (ms)');
caT = carec(cellidx, :)';
znT = znrec(cellidx, :)';
ieT = IE(cellidx, :)';
%}
%% Figure 7D (cueZpp)
ya = [1,Nt]; xa = [0, cuetime];
cueZpp_ =  min(0.6, cueZpp);

figure(122); clf; imagesc(xa, ya, cueZpp_); title('cueZpp'); ax=gca; ax.CLim = [0 5];
colormap([0 0 0; 1 0 1; 1 0 1; 1 0 1; 1 0 1; 0 1 1]);
set(gcf, 'Position', [ 1400        100         150         300]);
% axis off
xlabel("time (ms)"); ylabel("i.d. of neurons");

%% Figure S4E (recall)
showRcl; set(gcf, 'Position', [ 1517        173         490         544]); %fig11

% calc cumulative recall (cumrecallm)

nc = length(fircl);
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

cumrecallm = cumsum(recallm)/Nam;
idx = 1;
incomplete =1;
while(incomplete)
    idx = idx +1;
    if sum(ones(1,nzm) - cumrecallm(idx,:)) < 0.1
        incomplete = 0;
    end
end
nc_ = idx +100;
rcltime_ = nc_*dt;

figure(13); clf
fig1 = subplot(2,1,1); 
plot(fig1, fircl(:,1)*dt, fircl(:,2),'.');
axis([0 rcltime_ 1 Nt]); 
set(fig1, 'Ydir', 'reverse');  
title("Raster during recall");
 ylabel('i.d. of neurons');

fig2 = subplot(2,1,2); 
tw = 0:dt:rcltime_-dt;
plot(fig2, tw, cumrecallm(1:nc_,1)); axis([0 rcltime_ 0 1]);
hold on
for iz=2:nzm
    plot(fig2, tw, cumrecallm(1:nc_,iz));
end
ylabel('cumulative recall');
xlabel('time (ms)');
set(gcf, 'Position', [ 1543        180         600       428]); %  552]); %fig13


