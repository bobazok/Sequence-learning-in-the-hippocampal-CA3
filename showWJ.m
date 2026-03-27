%set(0, 'DefaultFigureWindowStyle', 'docked');
figure(6)
datacursormode
clf
imagesc(WJee); axis tight equal;
colorbar
%caxis([0,Gacmax/3])
caxis([0, 2])
%title('WJee')

%xlim([0 min(Ne, Nam*(nzm+1))])
%ylim([0 min(Ne, Nam*(nzm+1))])
    
datacursormode on
dcm = datacursormode(gcf);
set(dcm,'DisplayStyle','window')
%shortcut

title('Wee');
xlabel("presyn cell id");  ylabel("postsyn cell id");