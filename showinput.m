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

%% plot
figure(23); clf;
plot(inPp(:,1), inPp(:,2), '.', inMf(:,1), inMf(:,2), '.');
fig = gcf; ax = fig.CurrentAxes;
ax.YDir = 'reverse';  axis([0 enctime 0 Nt]);
set(gcf, 'Position', [1500         250        500         741]);
%set(gcf, 'Position', [1500         250        250         370]);
title('input pattern');
%dcm = datacursormode(gcf); set(dcm,'DisplayStyle','window')

%% plot
%{
figure(231); clf;
plot(inPp(:,1), inPp(:,2), '.', inMf(:,1), inMf(:,2), '.');
fig = gcf; ax = fig.CurrentAxes; 
ax.YDir = 'reverse'; axis([0 enctime 0 Nt]);
set(ax, 'YTickLabel', []); set(ax, 'XTickLabel', []); 
set(gcf, 'Position', [1500         250        500         741]);
%title('input pattern');
%dcm = datacursormode(gcf); set(dcm,'DisplayStyle','window')

%%
figure(24); clf;
plot(inPp(:,1), inPp(:,2), '.', inMf(:,1), inMf(:,2), '.');
fig = gcf; ax = fig.CurrentAxes;
ax.YDir = 'reverse';  axis([0 400 0 100]);
 set(gcf, 'Position', [1200         250        200    200]);
%}