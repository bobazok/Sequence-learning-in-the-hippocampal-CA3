figure(11); clf; 
ya = [1,Nt]; xa = [0, rcltime-dt];
image(xa, ya, vrcl, 'CdataMapping', 'scaled'); colorbar; 
caxis([-70, -30]); title('Vm-recall vs t'); %ylim([0 nam*nzp])
datacursormode on
title("Vm during recall");
xlabel("time (ms)"); ylabel("i.d. of neurons");
%dcm = datacursormode(gcf);
%set(dcm,'DisplayStyle','window')
