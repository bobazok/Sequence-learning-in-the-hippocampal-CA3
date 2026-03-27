
figure(4); clf;
ya = [0,Nt]; xa = [0, enctime];
image(xa, ya, venc, 'CdataMapping', 'scaled'); colorbar;
caxis([-70, -40])
title('Vm vs t during encoding')
datacursormode on
dcm = datacursormode(gcf); set(dcm,'DisplayStyle','window');
xlabel("time (ms)"); ylabel("i.d. of neurons");
%}

%tseries = dt*(1:encnt)';
%% Rastor plot for firing during encoding 

figure(3); clf; plot(firings(:,1)*dt, firings(:,2), '.');
fig = gcf; 
ax = fig.CurrentAxes;
ax.YDir = 'reverse';  axis([0 enctime 0 Nt]);
datacursormode on; dcm = datacursormode(gcf); set(dcm,'DisplayStyle','window')
title("rastor plot during encoding");
xlabel("time (ms)"); ylabel("i.d. of neurons");

