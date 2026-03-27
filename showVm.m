% usage: showVm(rcltime, 308, vrcl, Isyn, Ids)
function [] = showVm(time, cellidx, Vt, Is, Id)
global dt
figure(11)
clf
xt = 0:dt:time-dt;
fig1 = subplot(3,1,1); 
plot(fig1, xt, Vt(cellidx,:));
fig2 = subplot(3,1,2); 
plot(fig2, xt, Is(cellidx,:));
%plot(fig2, xt, Isyn(cellidx,:), xt, Isyn(cellidx,:));
fig3 = subplot(3,1,3); 
plot(fig3, xt, Id(cellidx,:));
%plot(fig3, xt, dsrec(cellidx,:), xt, dsrec(cellidx,:));
datacursormode on; dcm = datacursormode(gcf); set(dcm,'DisplayStyle','window')
end
