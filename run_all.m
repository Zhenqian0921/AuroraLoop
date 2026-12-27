function [R,out]=run_all()
% 单次完整教学实验，所有输出单独保留
root=fileparts(mfilename('fullpath'));
out=fullfile(root,'runs',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
assert(~isfolder(out)); mkdir(out)
fprintf('Run: %s\n',out)
for i=1:10
    name=sprintf('M%02d',i);
    R.(name)=feval(name);
end
R.bad=M01(5,true);
R.freeze=M07(1,32*ones(1,8),4000);
R.block=M07(1,[512 32*ones(1,7)]);
R.scan=zeros(8,3);
for i=1:8
    mm=[1 2 3 5 8 12 16 24]; t=mm(i)/1000;
    a=M02(20,t); b=M03(20,max(4,ceil(mm(i))),t);
    R.scan(i,:)=[mm(i),a.peak,b.peak];
end
R.mesh=zeros(3,6);
for i=1:3
    n=5*2^i; a=M03(n,n/5); b=M10(n/2,5*n); c=M08(20/n);
    R.mesh(i,:)=[n,a.peak,b.dp,b.wall(end),20/n,max(c.junction)];
end
save(fullfile(out,'fields.mat'),'R')
raw=load(fullfile(out,'fields.mat'));
assert(isequaln(raw.R,R))
tab=array2table(R.mesh,'VariableNames',{'plateN','peak_C','dp_Pa','wallEnd_C','dt_s','junctionMax_C'});
disp(tab); writetable(tab,fullfile(out,'refinement.csv'))
writetable(array2table(R.scan,'VariableNames',{'mm','thin_C','solid_C'}),fullfile(out,'thickness.csv'))
a=R.M09; b=R.M10; c=R.M08;
writetable(table(c.time,c.T(:,1),c.T(:,2),c.junction,'VariableNames',{'s','hot_C','cold_C','junction_C'}),fullfile(out,'transient.csv'))
writetable(table(b.z,b.bulk(2:end),b.wall,b.reduced,b.Nu,'VariableNames',{'z_m','bulk_C','wall_C','Nu4_C','Nu'}),fullfile(out,'duct.csv'))
writetable(table(a.speed,a.A,a.mass,a.peak,'VariableNames',{'speedRatio','area_m2','kg','junction_C'}),fullfile(out,'optimum.csv'))
fprintf('M01 surfaces %.6f %.6f C, wrong hot %.6f C\n',R.M01.surface(1),R.M01.surface(2),R.bad.surface(1))
fprintf('M07 nominal %.4f C, half load return %.4f C, blocked %.4f C\n',max(R.M07.junction),R.freeze.cold,max(R.block.junction))
fprintf('M08 peak %.4f C, energy defect %.3g J\n',max(c.junction),max(abs(c.energy)))
fprintf('M09 %.3f speed, %.5f m2, %.5f kg\n',a.speed(a.idx),a.A(a.idx),a.minimum)
fprintf('M10 dp %.5f Pa, bulk error %.3g K, Nu4 outlet wall error %+.4f K\n',b.dp,b.bulkError,b.wallError(end))
f=figure('Visible','off','Color','w','Position',[20 20 1440 1080]);
theme(f,"light")
clean=onCleanup(@()close(f));
tiledlayout(f,3,3,'TileSpacing','compact')
nexttile; plot(1000*R.M01.x,[R.M01.T R.bad.T],'-o'); legend('FVM','missing half cell'); title('M01  Cell centres'); xlabel('mm'); ylabel('deg C')
nexttile; imagesc(1000*R.M03.x,1000*R.M03.x,R.M03.top); axis image; colorbar; title('M03  Surface / deg C'); xlabel('mm')
nexttile; plot(R.scan(:,1),R.scan(:,2:3),'-o');legend('2D','3D'); title('M02 / M03  Peak / deg C'); xlabel('Thickness / mm')
nexttile; plot(1:40,[R.M05.wall R.M05.fluid(2:end) R.M04.T(2:end)']); title('M04 / M05  Temperature / deg C'); legend('Wall','Coupled','Uniform heat'); xlabel('Cell')
nexttile; bar([R.M07.q;R.block.q]'); title('M06 / M07  Branch flow / L per min');legend('Normal','Obstructed');xlabel('Branch')
nexttile; plot(c.time,[c.T c.junction]); yline(85,'r--');legend('Hot','Cold','Chip');title('M08  Fault / deg C');xlabel('Time / s')
nexttile; plot(a.speed,a.mass); hold on; plot(a.speed(a.idx),a.minimum,'ro'); title('M09  Equivalent mass / kg');xlabel('Speed ratio')
nexttile; imagesc(b.velocity);axis image;colorbar;title('M10  Velocity / m per s');xlabel('Cross-section cell')
nexttile; plot(b.z*1000,[b.bulk(2:end) b.wall b.reduced]);legend('Bulk','Wall','Nu = 4');title('M10  Temperature / deg C'); xlabel('Axial distance / mm')
exportgraphics(f,fullfile(out,'overview.png'),'Resolution',140)
info=imfinfo(fullfile(out,'overview.png')); assert(info.Width>1000)
results=runtests(fullfile(root,'tests'));
disp(table(results)); assertSuccess(results);
fprintf('PASS %d tests. Numerical checks only.\n',numel(results))
end
