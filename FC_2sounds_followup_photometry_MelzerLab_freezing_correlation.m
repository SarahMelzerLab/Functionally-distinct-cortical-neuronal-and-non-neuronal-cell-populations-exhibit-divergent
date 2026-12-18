%code written by the MelzerLab and published in Heimbach et al 2026

% move all analysis.mat files for drug application into a folder 'analysis'
% with the subfolders 'Peptide' and 'ctrl'

addpath('S:\MelzerLab\Lab\MatlabScripts');
close all
clearvars -except directorynew1 directorynew2 directorynew3 directorySave
TotalGroups=input('how many groups do you want to include? Currently for up to 3 groups')
Behavior=input('type 1 if you analyzed freezing behavior, type 0 if NOT')
mBeRFPNorm=input('type 1 for normalization to mBeRFP, type 0 if NOT')
soundduration=30;%soundduration in sec
plotmin=-10;% chaMWnge if you want to change the range of DFF to plot
plotmax=10;% change if you want to change the range of DFF to plot
colorcodeSound=[0.8 0.8 0];% change if you want to have the sound indicating bars plotted in another color
colorcodeShock=[0.8 0.2 0.2];%
if TotalGroups<3
    directorynew3=[];
if TotalGroups<2
        directorynew2=[];
end
end
%% for simple averaged plot
    close all
for l=1:TotalGroups
    exclude=[];
    disp(strcat(['select group',num2str(l)]))
    if l==1
    directorynew1=uigetdir;%select the folder
    cd(directorynew1)
    directorynew=directorynew1;
    elseif l==2
     directorynew2=uigetdir;%select the folder
     cd(directorynew2)
     directorynew=directorynew2;
    elseif l==3
      directorynew3=uigetdir;%select the folder
      cd(directorynew3)
      directorynew=directorynew3;
    end
    
    filelist=dir('*ret_photometryAnalysis.mat');
    if mBeRFPNorm==1
    for k=1:length(filelist)
        load(filelist(k).name)
        if mean(Sig3calibrated(sound_paired(1)-(60*30):sound_paired(1)-1))<1.5 %exclude mice that have too weak mBeRFP fluorescence: too little expression!
            exclude=[exclude,k];
        end
    end
    exclude
    filelist(exclude)=[];
    end


    %make data matrices:
    TAfreezingstartall=zeros(length(filelist),360);
    TAfreezingendall=zeros(length(filelist),360);
    TAsound1startall1_5=zeros(length(filelist),2700);
    TAsound1startall11_15=zeros(length(filelist),2700);
    TAsound1startall6_10=zeros(length(filelist),2700);
    TAsound1startall=zeros(length(filelist),2700);
    TAsound2startall1_5=zeros(length(filelist),2700);
    TAsound2startall11_15=zeros(length(filelist),2700);
    TAsound2startall6_10=zeros(length(filelist),2700);
    TAsound2startall=zeros(length(filelist),2700);
if mBeRFPNorm==1
    mBeRFPbaseline=zeros(length(filelist),1);
    GCaMPbaseline=zeros(length(filelist),1);
end

     for k=1:length(filelist)
         load(filelist(k).name)
         if Behavior==1
         TAfreezingstartall(k,:)=mean(TAfreezingstart,1);
         TAfreezingendall(k,:)=mean(TAfreezingend,1);
         end
         TAsound1startall(k,:)=mean(TAsound1start,1); %to subtract baseline if the traces shift too much due to fiber rotation and or pure bleaching correction-mean(mean(TAsound1start(:,1:900)));
         TAsound1startall1_5(k,:)=mean(TAsound1start(1:5,:),1);
         TAsound1startall6_10(k,:)=mean(TAsound1start(6:10,:),1);
         TAsound1startall11_15(k,:)=mean(TAsound1start(11:15,:),1);
         TAsound2startall(k,:)=mean(TAsound2start,1);
         TAsound2startall1_5(k,:)=mean(TAsound2start(1:5,:),1);
         TAsound2startall6_10(k,:)=mean(TAsound2start(6:10,:),1);
         TAsound2startall11_15(k,:)=mean(TAsound2start(11:15,:),1);
         if mBeRFPNorm==1
             mBeRFPbaseline(k)=mean(Sig3calibrated(1:sound_paired(1)-1));%autofluorescence in this channel is negligable
             GCaMPbaseline(k)=mean(Sig1calibrated(1:sound_paired(1)-1))-autofluorescence;
         end
         
     end

     

     if mBeRFPNorm==1
         for k=1:length(filelist)
         if Behavior==1
         TAfreezingstartall(k,:)=(((TAfreezingstartall(k,:)*GCaMPbaseline(k)/100)+GCaMPbaseline(k))/mBeRFPbaseline(k))*100;
         TAfreezingendall(k,:)=(((TAfreezingendall(k,:)*GCaMPbaseline(k)/100)+GCaMPbaseline(k))/mBeRFPbaseline(k))*100;
         end
         TAsound1startall(k,:)=(((TAsound1startall(k,:)*GCaMPbaseline(k)/100)+GCaMPbaseline(k))/mBeRFPbaseline(k))*100;
         TAsound1startall1_5(k,:)=(((TAsound1startall1_5(k,:)*GCaMPbaseline(k)/100)+GCaMPbaseline(k))/mBeRFPbaseline(k))*100;
         TAsound1startall6_10(k,:)=(((TAsound1startall6_10(k,:)*GCaMPbaseline(k)/100)+GCaMPbaseline(k))/mBeRFPbaseline(k))*100;
         TAsound1startall11_15(k,:)=(((TAsound1startall11_15(k,:)*GCaMPbaseline(k)/100)+GCaMPbaseline(k))/mBeRFPbaseline(k))*100;
         TAsound2startall(k,:)=(((TAsound2startall(k,:)*GCaMPbaseline(k)/100)+GCaMPbaseline(k))/mBeRFPbaseline(k))*100;
         TAsound2startall1_5(k,:)=(((TAsound2startall1_5(k,:)*GCaMPbaseline(k)/100)+GCaMPbaseline(k))/mBeRFPbaseline(k))*100;
         TAsound2startall6_10(k,:)=(((TAsound2startall6_10(k,:)*GCaMPbaseline(k)/100)+GCaMPbaseline(k))/mBeRFPbaseline(k))*100;
         TAsound2startall11_15(k,:)=(((TAsound2startall11_15(k,:)*GCaMPbaseline(k)/100)+GCaMPbaseline(k))/mBeRFPbaseline(k))*100;
         end
     end

     plotmin1=min(TAsound1startall(:))-std(mean(TAsound1startall,2));% change if you want to change the range of DFF to plot
     plotmax1=max(TAsound1startall(:))+std(mean(TAsound1startall,2));% change if you want to change the range of DFF to plot
     plotmin2=min(mean(TAsound1startall,1))-max(std(TAsound1startall))-20;% change if you want to change the range of DFF to plot
     plotmax2=max(mean(TAsound1startall,1))+max(std(TAsound1startall))+20;% change if you want to change the range of DFF to plot


    %define colors:
    if l==1
        colorcode=[0.4 0.6 0.6];%colors for first group: pink
        figure('position',[500,50,900,1200]);%distance from left, distance from bottom, width, height
    elseif l==2
        colorcode=[0.4 0.4 0.6];%colors for 2nd group: light blue
    elseif l==3
        colorcode=[0.5 0.5 0.5];%colors for 3rd group: grey
    elseif l==4
        colorcode=[0.4 1 0.6];%colors for 4rd group
    elseif l==5
        colorcode=[0.2 1 0.6];%colors for 5th group
    elseif l==6
        colorcode=[0.4 1 0.2];%colors for 6th group
    elseif l==7
        colorcode=[0.4 0.2 0.6];%colors for 7th group
    end
    %

    %figure('Position', [100, 100, 1200, 800]);
    % make figures
    if Behavior==1
    subplot(5,4,17,'XTick',1:90:360,'XTickLabel',-6:3:6);hold on
    plot(TAfreezingstartall','Color',colorcode);
    plot(mean(TAfreezingstartall),'Color',colorcode,'LineWidth',1)
    if l==TotalGroups
    plot([181,181],[plotmin1,plotmax1],'--','Color',colorcodeSound)
    end
    axis('tight');xlabel('time after freezing start [sec]');
    if mBeRFPNorm==1
        ylabel('F/mBeRFP [%]')
    else
        ylabel('DF/F [%]')
    end
    title('freezing start')
    [~, name, ~] = fileparts(directorynew);
    text(5, plotmax1-(l*10), name, 'FontSize', 10, 'Color', colorcode, 'Rotation', 0);
    
    subplot(5,4,18,'XTick',1:90:360,'XTickLabel',-6:3:6);hold on
    plot(TAfreezingendall','Color',colorcode);
    plot(mean(TAfreezingendall),'Color',colorcode,'LineWidth',1)
    if l==TotalGroups
    plot([181,181],[plotmin1,plotmax1],'--','Color',colorcodeSound)
    end
    axis('tight');xlabel('time after freezing end [sec]');
    if mBeRFPNorm==1
        ylabel('F/mBeRFP [%]')
    else
        ylabel('DF/F [%]')
    end
    title('freezing end')

    subplot(5,4,19,'XTick',1:90:360,'XTickLabel',-6:3:6);hold on
    Xstd=std(TAfreezingstartall)/sqrt(length(TAfreezingstartall(:,1)));
    for i=1:length(TAfreezingstartall(1,:))-1
            errBoxY = [mean(TAfreezingstartall(:,i))-Xstd(i),mean(TAfreezingstartall(:,i))+Xstd(i), mean(TAfreezingstartall(:,i))+Xstd(i),mean(TAfreezingstartall(:,i))-Xstd(i)];
            errBoxX=[i,i,i+1,i+1];
            fill(errBoxX',errBoxY',colorcode,'FaceAlpha',0.3,'EdgeAlpha',0)
    end        
    plot(mean(TAfreezingstartall),'Color',colorcode,'LineWidth',1)
    if l==TotalGroups
    plot([181,181],[plotmin2,plotmax2],'--','Color',colorcodeSound)
    end
    axis('tight');xlabel('time after freezing start [sec]');
% ylim([-5 10]);
    if mBeRFPNorm==1
        ylabel('F/mBeRFP [%]')
    else
        ylabel('DF/F [%]')
    end
    title('freezing start (mean, SEM)')
    
    subplot(5,4,20,'XTick',1:90:360,'XTickLabel',-6:3:6);hold on
    Xstd=std(TAfreezingendall)/sqrt(length(TAfreezingendall(:,1)));
    for i=1:length(TAfreezingendall(1,:))-1
            errBoxY = [mean(TAfreezingendall(:,i))-Xstd(i),mean(TAfreezingendall(:,i))+Xstd(i), mean(TAfreezingendall(:,i+1))+Xstd(i+1),mean(TAfreezingendall(:,i+1))-Xstd(i+1)];
            errBoxX=[i,i,i+1,i+1];
            fill(errBoxX',errBoxY',colorcode,'FaceAlpha',0.3,'EdgeAlpha',0)
    end    
    plot(mean(TAfreezingendall),'Color',colorcode,'LineWidth',1)
    if l==TotalGroups
    plot([181,181],[plotmin2,plotmax2],'--','Color',colorcodeSound)
    end
    axis('tight');xlabel('time after freezing end [sec]');
%  ylim([-5 10]);
    if mBeRFPNorm==1
        ylabel('F/mBeRFP [%]')
    else
        ylabel('DF/F [%]')
    end
    title('freezing end (mean, SEM)')


    end
    
    subplot(5,4,1,'XTick',1:300:2700,'XTickLabel',-30:10:60);hold on
    if l==TotalGroups %plot sound and shock bars only once
    fill([901,901,900+(soundduration*30),900+(soundduration*30)],[plotmin1,plotmax1,plotmax1,plotmin1],colorcodeSound,'EdgeColor','none','FaceAlpha',0.4)
    fill([900+((soundduration-1)*30),900+((soundduration-1)*30),900+(soundduration*30),900+(soundduration*30)],[plotmin1,plotmax1,plotmax1,plotmin1],colorcodeShock,'EdgeColor','none','FaceAlpha',0.4)
    end
    plot(TAsound1startall1_5','Color',colorcode);
    %plot(mean(TAsound1startall1_5),'Color',colorcode,'LineWidth',1)
    axis('tight');xlabel('time after paired sound start [sec]');
    ylim([-20 plotmax1]);
    if mBeRFPNorm==1
        ylabel('F/mBeRFP [%]')
    else
        ylabel('DF/F [%]')
    end
    title('trials 1-5')
    slash=find(directorynew=='\');
    text(5,plotmax1-(l*10),strcat(directorynew(slash(end)+1:end)),'FontSize',10,'Color',colorcode,'Rotation',0)


    subplot(5,4,2,'XTick',1:300:2700,'XTickLabel',-30:10:60);hold on
    if l==TotalGroups %plot sound and shock bars only once
        fill([901,901,900+(soundduration*30),900+(soundduration*30)],[plotmin1,plotmax1,plotmax1,plotmin1],colorcodeSound,'EdgeColor','none','FaceAlpha',0.4)
        fill([900+((soundduration-1)*30),900+((soundduration-1)*30),900+(soundduration*30),900+(soundduration*30)],[plotmin1,plotmax1,plotmax1,plotmin1],colorcodeShock,'EdgeColor','none','FaceAlpha',0.4)
    end
    plot(TAsound1startall6_10','Color',colorcode);
    %plot(mean(TAsound1startall6_10),'Color',colorcode,'LineWidth',1)
    axis('tight');xlabel('time after paired sound start [sec]');
ylim([-20 plotmax1]);
    if mBeRFPNorm==1
        ylabel('F/mBeRFP [%]')
    else
        ylabel('DF/F [%]')
    end
    title('trials 6-10')

    subplot(5,4,3,'XTick',1:300:2700,'XTickLabel',-30:10:60);hold on
    if l==TotalGroups %plot sound and shock bars only once
    fill([901,901,900+(soundduration*30),900+(soundduration*30)],[plotmin1,plotmax1,plotmax1,plotmin1],colorcodeSound,'EdgeColor','none','FaceAlpha',0.4)
    fill([900+((soundduration-1)*30),900+((soundduration-1)*30),900+(soundduration*30),900+(soundduration*30)],[plotmin1,plotmax1,plotmax1,plotmin1],colorcodeShock,'EdgeColor','none','FaceAlpha',0.4)
    end
    plot(TAsound1startall11_15','Color',colorcode);
    %plot(mean(TAsound1startall11_15),'Color',colorcode,'LineWidth',1)
    axis('tight');xlabel('time after paired sound start [sec]');
   ylim([-20 plotmax1]);
    if mBeRFPNorm==1
        ylabel('F/mBeRFP [%]')
    else
        ylabel('DF/F [%]')
    end
    title('trials 11-15')
             
    subplot(5,4,4,'XTick',1:300:2700,'XTickLabel',-30:10:60);hold on
    if l==TotalGroups %plot sound and shock bars only once
    fill([901,901,900+(soundduration*30),900+(soundduration*30)],[plotmin1,plotmax1,plotmax1,plotmin1],colorcodeSound,'EdgeColor','none','FaceAlpha',0.4)
    fill([900+((soundduration-1)*30),900+((soundduration-1)*30),900+(soundduration*30),900+(soundduration*30)],[plotmin1,plotmax1,plotmax1,plotmin1],colorcodeShock,'EdgeColor','none','FaceAlpha',0.4)
    end
    plot(TAsound1startall','Color',colorcode);
    %plot(mean(TAsound1startall),'Color',colorcode,'LineWidth',1)
    axis('tight');xlabel('time after paired sound start [sec]');
    ylim([-20 plotmax1]);
    if mBeRFPNorm==1
        ylabel('F/mBeRFP [%]')
    else
        ylabel('DF/F [%]')
    end
    title('all trials')

    subplot(5,4,9,'XTick',1:300:2700,'XTickLabel',-30:10:60);hold on
    if l==TotalGroups %plot sound and shock bars only once
    fill([901,901,900+(soundduration*30),900+(soundduration*30)],[plotmin2,plotmax2,plotmax2,plotmin2],colorcodeSound,'EdgeColor','none','FaceAlpha',0.4)
    fill([900+((soundduration-1)*30),900+((soundduration-1)*30),900+(soundduration*30),900+(soundduration*30)],[plotmin2,plotmax2,plotmax2,plotmin2],colorcodeShock,'EdgeColor','none','FaceAlpha',0.4)
    end
    Xstd=std(TAsound1startall1_5)/sqrt(length(TAsound1startall1_5(:,1)));
    for i=1:length(TAsound1startall1_5(1,:))-1
            errBoxY = [mean(TAsound1startall1_5(:,i))-Xstd(i),mean(TAsound1startall1_5(:,i))+Xstd(i), mean(TAsound1startall1_5(:,i))+Xstd(i),mean(TAsound1startall1_5(:,i))-Xstd(i)];
            errBoxX=[i,i,i+1,i+1];
            fill(errBoxX',errBoxY',colorcode,'FaceAlpha',0.3,'EdgeAlpha',0)
    end   
    plot(mean(TAsound1startall1_5),'Color',colorcode,'LineWidth',1)
    axis('tight');xlabel('time after paired sound start [sec]');
 ylim([-10 plotmax2]);
    if mBeRFPNorm==1
        ylabel('F/mBeRFP [%]')
    else
        ylabel('DF/F [%]')
    end
    title('trials 1-5 (mean, SEM)')
    text(5,plotmax2-(l*10),strcat(directorynew(slash(end)+1:end)),'FontSize',10,'Color',colorcode,'Rotation',0)

    subplot(5,4,10,'XTick',1:300:2700,'XTickLabel',-30:10:60);hold on
    if l==TotalGroups %plot sound and shock bars only once
    fill([901,901,900+(soundduration*30),900+(soundduration*30)],[plotmin2,plotmax2,plotmax2,plotmin2],colorcodeSound,'EdgeColor','none','FaceAlpha',0.4)
    fill([900+((soundduration-1)*30),900+((soundduration-1)*30),900+(soundduration*30),900+(soundduration*30)],[plotmin2,plotmax2,plotmax2,plotmin2],colorcodeShock,'EdgeColor','none','FaceAlpha',0.4)
    end
    Xstd=std(TAsound1startall6_10)/sqrt(length(TAsound1startall6_10(:,1)));
    for i=1:length(TAsound1startall6_10(1,:))-1
            errBoxY = [mean(TAsound1startall6_10(:,i))-Xstd(i),mean(TAsound1startall6_10(:,i))+Xstd(i), mean(TAsound1startall6_10(:,i))+Xstd(i),mean(TAsound1startall6_10(:,i))-Xstd(i)];
            errBoxX=[i,i,i+1,i+1];
            fill(errBoxX',errBoxY',colorcode,'FaceAlpha',0.3,'EdgeAlpha',0)
    end   
    plot(mean(TAsound1startall6_10),'Color',colorcode,'LineWidth',1)
    axis('tight');xlabel('time after paired sound start [sec]');
 ylim([-10 plotmax2]);
    if mBeRFPNorm==1
        ylabel('F/mBeRFP [%]')
    else
        ylabel('DF/F [%]')
    end
    title('trials 6-10 (mean, SEM)')

    subplot(5,4,11,'XTick',1:300:2700,'XTickLabel',-30:10:60);hold on
    if l==TotalGroups %plot sound and shock bars only once
    fill([901,901,900+(soundduration*30),900+(soundduration*30)],[plotmin2,plotmax2,plotmax2,plotmin2],colorcodeSound,'EdgeColor','none','FaceAlpha',0.4)
    fill([900+((soundduration-1)*30),900+((soundduration-1)*30),900+(soundduration*30),900+(soundduration*30)],[plotmin2,plotmax2,plotmax2,plotmin2],colorcodeShock,'EdgeColor','none','FaceAlpha',0.4)
    end
    Xstd=std(TAsound1startall11_15)/sqrt(length(TAsound1startall11_15(:,1)));
    for i=1:length(TAsound1startall11_15(1,:))-1
            errBoxY = [mean(TAsound1startall11_15(:,i))-Xstd(i),mean(TAsound1startall11_15(:,i))+Xstd(i), mean(TAsound1startall11_15(:,i))+Xstd(i),mean(TAsound1startall11_15(:,i))-Xstd(i)];
            errBoxX=[i,i,i+1,i+1];
            fill(errBoxX',errBoxY',colorcode,'FaceAlpha',0.3,'EdgeAlpha',0)
    end   
    plot(mean(TAsound1startall11_15),'Color',colorcode,'LineWidth',1)
    axis('tight');xlabel('time after paired sound start [sec]');
 ylim([-10 plotmax2]);
    if mBeRFPNorm==1
        ylabel('F/mBeRFP [%]')
    else
        ylabel('DF/F [%]')
    end
    title('trials 11-15 (mean, SEM)')
             
    subplot(5,4,12,'XTick',1:300:2700,'XTickLabel',-30:10:60);hold on
    if l==TotalGroups %plot sound and shock bars only once
    fill([901,901,900+(soundduration*30),900+(soundduration*30)],[plotmin2,plotmax2,plotmax2,plotmin2],colorcodeSound,'EdgeColor','none','FaceAlpha',0.4)
    fill([900+((soundduration-1)*30),900+((soundduration-1)*30),900+(soundduration*30),900+(soundduration*30)],[plotmin2,plotmax2,plotmax2,plotmin2],colorcodeShock,'EdgeColor','none','FaceAlpha',0.4)
    end
    Xstd=std(TAsound1startall)/sqrt(length(TAsound1startall(:,1)));
    for i=1:length(TAsound1startall(1,:))-1
            errBoxY = [mean(TAsound1startall(:,i))-Xstd(i),mean(TAsound1startall(:,i))+Xstd(i), mean(TAsound1startall(:,i))+Xstd(i),mean(TAsound1startall(:,i))-Xstd(i)];
            errBoxX=[i,i,i+1,i+1];
            fill(errBoxX',errBoxY',colorcode,'FaceAlpha',0.3,'EdgeAlpha',0)
    end   
    plot(mean(TAsound1startall),'Color',colorcode,'LineWidth',1)
    axis('tight');xlabel('time after paired sound start [sec]');
  ylim([-10 plotmax2]);
    if mBeRFPNorm==1
        ylabel('F/mBeRFP [%]')
    else
        ylabel('DF/F [%]')
    end
    title('all trials (mean, SEM)')

    %plot unpaired sound
    subplot(5,4,5,'XTick',1:300:2700,'XTickLabel',-30:10:60);hold on
    if l==TotalGroups
    fill([901,901,900+(soundduration*30),900+(soundduration*30)],[plotmin1,plotmax1,plotmax1,plotmin1],colorcodeSound,'EdgeColor','none','FaceAlpha',0.4)
    end
    plot(TAsound2startall1_5','Color',colorcode);
    %plot(mean(TAsound2startall1_5),'Color',colorcode,'LineWidth',1)
    axis('tight');xlabel('time after unpaired sound start [sec]');
ylim([-20 plotmax1]);
    if mBeRFPNorm==1
        ylabel('F/mBeRFP [%]')
    else
        ylabel('DF/F [%]')
    end
    title('trials 1-5')
    slash=find(directorynew=='\');
    %text(5,10-l,strcat(directorynew(slash(end)+1:end)),'FontSize',10,'Color',colorcode,'Rotation',0)


    subplot(5,4,6,'XTick',1:300:2700,'XTickLabel',-30:10:60);hold on
    if l==TotalGroups
    fill([901,901,900+(soundduration*30),900+(soundduration*30)],[plotmin1,plotmax1,plotmax1,plotmin1],colorcodeSound,'EdgeColor','none','FaceAlpha',0.4)
    end
    plot(TAsound2startall6_10','Color',colorcode);
    %plot(mean(TAsound2startall6_10),'Color',colorcode,'LineWidth',1)
    axis('tight');xlabel('time after unpaired sound start [sec]');
ylim([-20 plotmax1]);
    if mBeRFPNorm==1
        ylabel('F/mBeRFP [%]')
    else
        ylabel('DF/F [%]')
    end
    title('trials 6-10')

    subplot(5,4,7,'XTick',1:300:2700,'XTickLabel',-30:10:60);hold on
    if l==TotalGroups
    fill([901,901,900+(soundduration*30),900+(soundduration*30)],[plotmin1,plotmax1,plotmax1,plotmin1],colorcodeSound,'EdgeColor','none','FaceAlpha',0.4)
    end
    plot(TAsound2startall11_15','Color',colorcode);
    %plot(mean(TAsound2startall11_15),'Color',colorcode,'LineWidth',1)
    axis('tight');xlabel('time after unpaired sound start [sec]');
ylim([-20 plotmax1]);
    if mBeRFPNorm==1
        ylabel('F/mBeRFP [%]')
    else
        ylabel('DF/F [%]')
    end
    title('trials 11-15')
            
             
    subplot(5,4,8,'XTick',1:300:2700,'XTickLabel',-30:10:60);hold on
    if l==TotalGroups
    fill([901,901,900+(soundduration*30),900+(soundduration*30)],[plotmin1,plotmax1,plotmax1,plotmin1],colorcodeSound,'EdgeColor','none','FaceAlpha',0.4)
    end
    plot(TAsound2startall','Color',colorcode);
    %plot(mean(TAsound2startall),'Color',colorcode,'LineWidth',1)
    axis('tight'); xlabel('time after unpaired sound start [sec]');
ylim([-20 plotmax1]);
    if mBeRFPNorm==1
        ylabel('F/mBeRFP [%]')
    else
        ylabel('DF/F [%]')
    end
    title('all trials')

    subplot(5,4,13,'XTick',1:300:2700,'XTickLabel',-30:10:60);hold on
    if l==TotalGroups
    fill([901,901,900+(soundduration*30),900+(soundduration*30)],[plotmin2,plotmax2,plotmax2,plotmin2],colorcodeSound,'EdgeColor','none','FaceAlpha',0.4)
    end
    Xstd=std(TAsound2startall1_5)/sqrt(length(TAsound2startall1_5(:,1)));
    for i=1:length(TAsound2startall1_5(1,:))-1
            errBoxY = [mean(TAsound2startall1_5(:,i))-Xstd(i),mean(TAsound2startall1_5(:,i))+Xstd(i), mean(TAsound2startall1_5(:,i))+Xstd(i),mean(TAsound2startall1_5(:,i))-Xstd(i)];
            errBoxX=[i,i,i+1,i+1];
            fill(errBoxX',errBoxY',colorcode,'FaceAlpha',0.3,'EdgeAlpha',0)
    end   
    plot(mean(TAsound2startall1_5),'Color',colorcode,'LineWidth',1)
    axis('tight');xlabel('time after unpaired sound start [sec]');
ylim([-10 plotmax2]);
    if mBeRFPNorm==1
        ylabel('F/mBeRFP [%]')
    else
        ylabel('DF/F [%]')
    end
    title('trials 1-5 (mean, SEM)')
    %text(5,10-l,strcat(directorynew(slash(end)+1:end)),'FontSize',10,'Color',colorcode,'Rotation',0)

    subplot(5,4,14,'XTick',1:300:2700,'XTickLabel',-30:10:60);hold on
    if l==TotalGroups
    fill([901,901,900+(soundduration*30),900+(soundduration*30)],[plotmin2,plotmax2,plotmax2,plotmin2],colorcodeSound,'EdgeColor','none','FaceAlpha',0.4)
    end
    Xstd=std(TAsound2startall6_10)/sqrt(length(TAsound2startall6_10(:,1)));
    for i=1:length(TAsound2startall6_10(1,:))-1
            errBoxY = [mean(TAsound2startall6_10(:,i))-Xstd(i),mean(TAsound2startall6_10(:,i))+Xstd(i), mean(TAsound2startall6_10(:,i))+Xstd(i),mean(TAsound2startall6_10(:,i))-Xstd(i)];
            errBoxX=[i,i,i+1,i+1];
            fill(errBoxX',errBoxY',colorcode,'FaceAlpha',0.3,'EdgeAlpha',0)
    end   
    plot(mean(TAsound2startall6_10),'Color',colorcode,'LineWidth',1)
    axis('tight');xlabel('time after unpaired sound start [sec]');
    ylim([-10 plotmax2]);
    if mBeRFPNorm==1
        ylabel('F/mBeRFP [%]')
    else
        ylabel('DF/F [%]')
    end
    title('trials 6-10 (mean, SEM)')

    subplot(5,4,15,'XTick',1:300:2700,'XTickLabel',-30:10:60);hold on
    if l==TotalGroups
    fill([901,901,900+(soundduration*30),900+(soundduration*30)],[plotmin2,plotmax2,plotmax2,plotmin2],colorcodeSound,'EdgeColor','none','FaceAlpha',0.4)
    end
    Xstd=std(TAsound2startall11_15)/sqrt(length(TAsound2startall11_15(:,1)));
    for i=1:length(TAsound2startall11_15(1,:))-1
            errBoxY = [mean(TAsound2startall11_15(:,i))-Xstd(i),mean(TAsound2startall11_15(:,i))+Xstd(i), mean(TAsound2startall11_15(:,i))+Xstd(i),mean(TAsound2startall11_15(:,i))-Xstd(i)];
            errBoxX=[i,i,i+1,i+1];
            fill(errBoxX',errBoxY',colorcode,'FaceAlpha',0.3,'EdgeAlpha',0)
    end   
    plot(mean(TAsound2startall11_15),'Color',colorcode,'LineWidth',1)
    axis('tight');xlabel('time after unpaired sound start [sec]');
    ylim([-10 plotmax2]);
    if mBeRFPNorm==1
        ylabel('F/mBeRFP [%]')
    else
        ylabel('DF/F [%]')
    end
    title('trials 11-15 (mean, SEM)')
             
    subplot(5,4,16,'XTick',1:300:2700,'XTickLabel',-30:10:60);hold on
    if l==TotalGroups
    fill([901,901,900+(soundduration*30),900+(soundduration*30)],[plotmin2,plotmax2,plotmax2,plotmin2],colorcodeSound,'EdgeColor','none','FaceAlpha',0.4)
    end
    Xstd=std(TAsound2startall)/sqrt(length(TAsound2startall(:,1)));
    for i=1:length(TAsound2startall(1,:))-1
            errBoxY = [mean(TAsound2startall(:,i))-Xstd(i),mean(TAsound2startall(:,i))+Xstd(i), mean(TAsound2startall(:,i))+Xstd(i),mean(TAsound2startall(:,i))-Xstd(i)];
            errBoxX=[i,i,i+1,i+1];
            fill(errBoxX',errBoxY',colorcode,'FaceAlpha',0.3,'EdgeAlpha',0)
    end   
    plot(mean(TAsound2startall),'Color',colorcode,'LineWidth',1)
    axis('tight');xlabel('time after unpaired sound start [sec]');
ylim([-10 plotmax2]);
    if mBeRFPNorm==1
        ylabel('F/mBeRFP [%]')
    else
        ylabel('DF/F [%]')
    end
    title('all trials (mean, SEM)')


end

%% save everything
disp('select which folder to save the data in')
directorySave=uigetdir;%select the folder that has the two subfolders 'Peptide' and 'ctrl'
cd(directorySave)

if mBeRFPNorm==1
    print('-depsc','-painters','summary_F_mBeRFP');
    saveas(gcf,'summary_F_mBeRFP','png')
else
print('-depsc','-painters','summary_DFF');
saveas(gcf,'summary_DFF','png')
end

%% plot DeltaF correlation with freezing during sound
DeltaFFFreezCorr=input('1=plot correlation of DeltaFF with Freezing during sound; 0=none')
if DeltaFFFreezCorr==1
    %delay_sound_response=input('0=no delay; or add a delay for the fluorescence response to be calculated in seconds')
    delay_sound_response=0;%add a delay in seconds in case you want to look at only the late photometry response during each sound
   figure('Position',[100 100 1200 1200])
   for l=1:TotalGroups
    if l==1
        cd(directorynew1)
    elseif l==2
        cd(directorynew2)
    elseif l==3
        cd(directorynew3)
    end
    filelist=dir('*ret_photometryAnalysis.mat');
     filelist2=dir('*FC_photometryAnalysis.mat');
    CorrFF_Meanall_p=zeros(length(filelist),2);
    CorrFF_Meanall_unp=zeros(length(filelist),2);
    CorrFF_all_p=[];
    CorrFF_all_unp=[];
    CorrFF_all_p_norm=[];
    CorrFF_all_unp_norm=[];
    CorrFF_all_unp_normBL=[];
    CorrFF_all_p_normBL=[];
    CorrFF_all_p_normFC=[];
    CorrFF_all_unp_normFC=[];
    FC_paired_Meanall=zeros(length(filelist),1);
    FC_paired_shockMeanall=zeros(length(filelist),1);
    CorrFF_Meanall_p_normFC=zeros(length(filelist),2);
    CorrFF_Meanall_unp_normFC=zeros(length(filelist),2);

    
for k=1:length(filelist)
        load(filelist(k).name)
    FC_paired=[];
    FC_Unpaired=[];
    CorrFF_paired=zeros(length(sound_paired),2);
    CorrFF_Unpaired=zeros(length(sound_paired),2);
    freezingtimecourse=zeros(1,length(DeltaFF));
    freezingtimecourse(freezing)=1;
    if mBeRFPNorm==1
        DeltaFF=DeltaFF3;
    end
    for i=1:length(sound_paired)
        CorrFF_paired(i,1)=mean(DeltaFF(sound_paired(1,i)+(delay_sound_response*30):sound_paired(2,i)));
        CorrFF_paired_Max(i,1)=max(DeltaFF(sound_paired(1,i)+(delay_sound_response*30):sound_paired(2,i)));
        CorrFF_paired(i,2)=sum(freezingtimecourse(sound_paired(1,i):sound_paired(2,i)))/(sound_paired(2,i)-sound_paired(1,i)+1)*100;
        CorrFF_Unpaired(i,1)=mean(DeltaFF(sound_unpaired(1,i)+(delay_sound_response*30):sound_unpaired(2,i)));
        CorrFF_Unpaired(i,2)=sum(freezingtimecourse(sound_unpaired(1,i):sound_unpaired(2,i)))/(sound_unpaired(2,i)-sound_unpaired(1,i)+1)*100;
        Ret_paired(i)=mean(DeltaFF(sound_paired(1,i):sound_paired(2,i)));
        Ret_unpaired(i)=mean(DeltaFF(sound_unpaired(1,i):sound_unpaired(2,i)));
    end
    CorrFF_all_p=[CorrFF_all_p;[CorrFF_paired(:,1),CorrFF_paired(:,2)]];
    CorrFF_all_unp=[CorrFF_all_unp;[CorrFF_Unpaired(:,1),CorrFF_Unpaired(:,2)]];
    CorrFF_Meanall_p(k,:)=mean(CorrFF_paired,1);
    CorrFF_Meanall_pMax(k,2)=mean(CorrFF_paired(:,2));
    CorrFF_Meanall_pMax(k,1)=mean(CorrFF_paired_Max);
    CorrFF_Meanall_unp(k,:)=mean(CorrFF_Unpaired,1);
    CorrFF_all_p_norm=[CorrFF_all_p_norm;[(CorrFF_paired(:,1))/max(CorrFF_paired(:,1))*100,CorrFF_paired(:,2)/max(CorrFF_paired(:,2))*100]];
    CorrFF_all_unp_norm=[CorrFF_all_unp_norm;[(CorrFF_Unpaired(:,1))/max(CorrFF_Unpaired(:,1))*100,CorrFF_Unpaired(:,2)/max(CorrFF_Unpaired(:,2))*100]];
     CorrFF_all_p_normBL=[CorrFF_all_p_normBL;[CorrFF_paired(:,1)/max(DeltaFF(sound_paired(1,1)-1800:sound_paired(1,1)-1))*100,CorrFF_paired(:,2)]];
    CorrFF_all_unp_normBL=[CorrFF_all_unp_normBL;[CorrFF_Unpaired(:,1)/max(DeltaFF(sound_paired(1,1)-1800:sound_paired(1,1)-1))*100,CorrFF_Unpaired(:,2)]];
   
load(filelist2(k).name)
    if mBeRFPNorm==1
        DeltaFF=DeltaFF3;
    end
for i=1:length(sound_paired)
FC_paired(i)=max(DeltaFF(sound_paired(1,i):sound_paired(2,i)-30));
FC_Unpaired(i)=max(DeltaFF(sound_unpaired(1,i):sound_unpaired(2,i)-30));
FC_paired_shock(i)=max(DeltaFF(sound_paired(2,i)-30:sound_paired(2,i)+30));
FC_Unpaired_shock(i)=max(DeltaFF(sound_unpaired(2,i)-30:sound_unpaired(2,i)+30));
end
    CorrFF_all_p_normFC=[CorrFF_all_p_normFC;[CorrFF_paired(:,1)/mean(FC_paired(1:15))*100,CorrFF_paired(:,2)]];%currently not used
    CorrFF_all_unp_normFC=[CorrFF_all_unp_normFC;[CorrFF_Unpaired(:,1)/mean(FC_Unpaired(1:15))*100,CorrFF_Unpaired(:,2)]];%currently not used
CorrFF_Meanall_p_normFC(k,:)=[mean(Ret_paired(1:15)),mean(CorrFF_paired(:,2))]; %column1=CS+ repsonse during retrieval, column 2 is freezing response during retrieval
CorrFF_Meanall_p_normFC(k,1)=CorrFF_Meanall_p_normFC(k,1)/mean(FC_paired(1:15))*100;% this is to normalize the retrieval responses to the FC responses; compares the peaks only
    CorrFF_Meanall_unp_normFC(k,:)=[mean(Ret_unpaired(1:15)),mean(CorrFF_Unpaired(:,2))];
    CorrFF_Meanall_unp_normFC(k,1)=CorrFF_Meanall_unp_normFC(k,1)/mean(FC_Unpaired(1:15))*100;
    FC_paired_Meanall(k,1)=mean(FC_paired(1:15));%this is to correlate peak FC CS+ responses across the 15 sounds to freezing on the next day
    FC_paired_shockMeanall(k,1)=mean(FC_paired_shock(11:15));
end

if l==1
    CorrFF_Meanall_p_Group1=CorrFF_Meanall_p;
    CorrFF_all_p_Group1=CorrFF_all_p;
end

subplot(6,4,l);hold on;
plot(CorrFF_Meanall_p(:,2),CorrFF_Meanall_p(:,1),'.','Color',[0.3 0.7 0.7])
ylabel('DeltaFF [%]')
xlabel('Freezing [%]')
title(strcat('mean CS+ - Group ',num2str(l)))
axis([0 100 -5 50])
regress=fit(CorrFF_Meanall_p(:,2),CorrFF_Meanall_p(:,1),'poly1');
plot(regress(1:100),'Color',[0.7 0.3 0.7])
R1 = corr(CorrFF_Meanall_p(:,2),CorrFF_Meanall_p(:,1));        % Pearson correlation
text(1,17,strcat('Pearson corr, R=',string(R1)),'FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')
%text(1,19,'Pearson corr & regression','FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')

subplot(6,4,2+l);hold on;
plot(CorrFF_Meanall_unp(:,2),CorrFF_Meanall_unp(:,1),'.','Color',[0.3 0.7 0.7])
ylabel('DeltaFF [%]')
xlabel('Freezing [%]')
title(strcat('CS- - Group ',num2str(l)))
axis([0 100 min(CorrFF_Meanall_unp(:,1))-5 max(CorrFF_Meanall_unp(:,1))+10])
regress=fit(CorrFF_Meanall_unp(:,2),CorrFF_Meanall_unp(:,1),'poly1');
plot(regress(1:100),'Color',[0.7 0.3 0.7])
R = corr(CorrFF_Meanall_unp(:,2),CorrFF_Meanall_unp(:,1));        % Pearson correlation
text(1,17,strcat('Pearson corr, R=',string(R)),'FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')
%text(1,19,'Pearson corr & regression','FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')

subplot(6,4,4+l);hold on;
plot(CorrFF_all_p(:,2),CorrFF_all_p(:,1),'.','Color',[0.3 0.7 0.7])
ylabel('DeltaFF [%]')
xlabel('Freezing [%]')
title(strcat('CS+ - Group ',num2str(l)))
axis([0 100 -10 30])
regress=fit(CorrFF_all_p(:,2),CorrFF_all_p(:,1),'poly1');
plot(regress(1:100),'Color',[0.7 0.3 0.7])
R = corr(CorrFF_all_p(:,2),CorrFF_all_p(:,1));        % Pearson correlation
text(1,17,strcat('Pearson corr, R=',string(R)),'FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')
%text(1,19,'Pearson corr & regression','FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')


subplot(6,4,8+l);hold on;
plot(CorrFF_all_p_norm(:,2),CorrFF_all_p_norm(:,1),'.','Color',[0.3 0.7 0.7])
ylabel('DeltaFF [%]')
xlabel('Freezing [%]')
title(strcat('CS+ - Group ',num2str(l),' F and freezing norm to max each'))
axis([0 100 -200 100])
regress=fit(CorrFF_all_p_norm(:,2),CorrFF_all_p_norm(:,1),'poly1');
plot(regress(1:100),'Color',[0.7 0.3 0.7])
R = corr(CorrFF_all_p_norm(:,2),CorrFF_all_p_norm(:,1));        % Pearson correlation
text(1,17,strcat('Pearson corr, R=',string(R)),'FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')
%text(1,19,'Pearson corr & regression','FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')


subplot(6,4,10+l);hold on;
plot(CorrFF_all_p_normBL(:,2),CorrFF_all_p_normBL(:,1),'.','Color',[0.3 0.7 0.7])
ylabel('DeltaFF [%]')
xlabel('Freezing [%]')
title(strcat('CS+ - Group ',num2str(l),' F norm to BL'))
axis([0 100 -50 100])
regress=fit(CorrFF_all_p_normBL(:,2),CorrFF_all_p_normBL(:,1),'poly1');
plot(regress(1:100),'Color',[0.7 0.3 0.7])
R = corr(CorrFF_all_p_normBL(:,2),CorrFF_all_p_normBL(:,1));        % Pearson correlation
text(1,17,strcat('Pearson corr, R=',string(R)),'FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')
%text(1,19,'Pearson corr & regression','FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')

subplot(6,4,12+l);hold on;
plot(CorrFF_all_p_normFC(:,2),CorrFF_all_p_normFC(:,1),'.','Color',[0.3 0.7 0.7])
ylabel('DeltaFF [%]')
xlabel('Freezing [%]')
title(strcat('CS+ normalized to FC vs freezing - Group ',num2str(l),' F norm to FC'))
axis([0 100 -80 100])
regress=fit(CorrFF_all_p_normFC(:,2),CorrFF_all_p_normFC(:,1),'poly1');
plot(regress(1:100),'Color',[0.7 0.3 0.7])
R = corr(CorrFF_all_p_normFC(:,2),CorrFF_all_p_normFC(:,1));        % Pearson correlation
text(1,17,strcat('Pearson corr, R=',string(R)),'FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')
%text(1,19,'Pearson corr & regression','FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')

subplot(6,4,14+l);hold on;
plot(CorrFF_Meanall_p_normFC(:,2),CorrFF_Meanall_p_normFC(:,1),'.','Color',[0.3 0.7 0.7])
ylabel('DeltaFF [%]')
xlabel('Freezing [%]')
title(strcat('mean CS+ normalized to FC vs freezing - Group ',num2str(l)))
axis([0 100 min(CorrFF_Meanall_p_normFC(:,1))-10 max(CorrFF_Meanall_p_normFC(:,1))+10])
regress=fit(CorrFF_Meanall_p_normFC(:,2),CorrFF_Meanall_p_normFC(:,1),'poly1');
plot(regress(1:100),'Color',[0.7 0.3 0.7])
R1 = corr(CorrFF_Meanall_p_normFC(:,2),CorrFF_Meanall_p_normFC(:,1));        % Pearson correlation
text(1,max(CorrFF_Meanall_p_normFC(:,1)),strcat('Pearson corr, R=',string(R1)),'FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')
%text(1,19,'Pearson corr & regression','FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')

% subplot(4,4,6+l);hold on;
% plot(CorrFF_all_unp(:,2),CorrFF_all_unp(:,1),'.','Color',[0.3 0.7 0.7])
% ylabel('DeltaFF [%]')
% xlabel('Freezing [%]')
% title(strcat('CS- - Group ',num2str(l)))
% axis([0 100 -10 30])
% regress=fit(CorrFF_all_unp(:,2),CorrFF_all_unp(:,1),'poly1');plot(regress(1:max(CorrFF_all_unp(:,2))),'Color',[0.7 0.3 0.7])
% R = corr(CorrFF_all_unp(:,2),CorrFF_all_unp(:,1));        % Pearson correlation
% text(1,17,strcat('Pearson corr, R=',string(R)),'FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')
% %text(1,19,'Pearson corr & regression','FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')
   

subplot(6,4,6+l);hold on;
plot(CorrFF_Meanall_pMax(:,2),CorrFF_Meanall_pMax(:,1),'.','Color',[0.3 0.7 0.7])
ylabel('DeltaFF [%]')
xlabel('Freezing [%]')
title(strcat('max CS+ retrieval vs freezing - Group ',num2str(l)))
axis([0 100 -10 200])
regress=fit(CorrFF_Meanall_pMax(:,2),CorrFF_Meanall_pMax(:,1),'poly1');
plot(regress(1:100),'Color',[0.7 0.3 0.7])
R1 = corr(CorrFF_Meanall_pMax(:,2),CorrFF_Meanall_pMax(:,1));        % Pearson correlation
text(1,17,strcat('Pearson corr, R=',string(R1)),'FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')
%text(1,19,'Pearson corr & regression','FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')

subplot(6,4,16+l);hold on;
plot(CorrFF_Meanall_p(:,2),FC_paired_Meanall,'.','Color',[0.3 0.7 0.7])%CorrFF_Meanall_p(:,2) is freezing level during retrieval
ylabel('DeltaFF [%]')
xlabel('Freezing [%]')
title(strcat('mean CS+ conditioning vs freezing - Group ',num2str(l)))
axis([0 100 0 max(FC_paired_Meanall)+10])
regress=fit(CorrFF_Meanall_p(:,2),FC_paired_Meanall,'poly1');
plot(regress(1:100),'Color',[0.7 0.3 0.7])
R1 = corr(CorrFF_Meanall_p(:,2),FC_paired_Meanall);        % Pearson correlation
text(1,17,strcat('Pearson corr, R=',string(R1)),'FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')
%text(1,19,'Pearson corr & regression','FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')

subplot(6,4,18+l);hold on;
plot(CorrFF_Meanall_p(:,2),FC_paired_shockMeanall,'.','Color',[0.3 0.7 0.7])%CorrFF_Meanall_p(:,2) is freezing level during retrieval
ylabel('DeltaFF [%]')
xlabel('Freezing [%]')
title(strcat('mean shock DFF conditioning vs freezing - Group ',num2str(l)))
axis([0 100 0 max(FC_paired_shockMeanall)+10])
regress=fit(CorrFF_Meanall_p(:,2),FC_paired_shockMeanall,'poly1');
plot(regress(1:100),'Color',[0.7 0.3 0.7])
R1 = corr(CorrFF_Meanall_p(:,2),FC_paired_shockMeanall);        % Pearson correlation
text(1,17,strcat('Pearson corr, R=',string(R1)),'FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')
%text(1,19,'Pearson corr & regression','FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')

subplot(6,4,20+l);hold on;
Discrimination=(CorrFF_Meanall_p(:,2)-CorrFF_Meanall_unp(:,2))./(CorrFF_Meanall_p(:,2)+CorrFF_Meanall_unp(:,2));%to calculate discrimination index for retrieval for each mouse
plot(CorrFF_Meanall_p(:,1),Discrimination,'.','Color',[0.3 0.7 0.7])  %CorrFF_Meanall_p(:,1) is CS+ response during retrieval
xlabel('DeltaFF [%]')
ylabel('Discrimination')
title(strcat('mean CS+ vs Discrimination - Group ',num2str(l)))
regress=fit(CorrFF_Meanall_p(:,1),Discrimination,'poly1');
plot(regress(1:100),'Color',[0.7 0.3 0.7])
axis([0 100 min(Discrimination)-0.1 max(Discrimination)+0.1])
R1 = corr(CorrFF_Meanall_p(:,1),Discrimination);        % Pearson correlation
text(0,0,strcat('Pearson corr, R=',string(R1)),'FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')

subplot(6,4,22+l);hold on;
Photometry_Discrimination=(CorrFF_Meanall_p(:,1)-CorrFF_Meanall_unp(:,1))./(CorrFF_Meanall_p(:,1)+CorrFF_Meanall_unp(:,1));%to calculate ratio of CS+ and CS- response for retrieval for each mouse
plot(Photometry_Discrimination,Discrimination,'.','Color',[0.3 0.7 0.7])  %CorrFF_Meanall_p(:,1) is CS+ response during retrieval
xlabel('DeltaFF Discrimination')
ylabel('Discrimination')
title(strcat('CS+/CS- vs Discrimination - Group ',num2str(l)))
regress=fit(Photometry_Discrimination,Discrimination,'poly1');
plot([-1:max(Photometry_Discrimination)+0.1],regress(-1:max(Photometry_Discrimination)+0.1),'Color',[0.7 0.3 0.7])
axis([min(Photometry_Discrimination)-0.1 max(Photometry_Discrimination)+0.1 min(Discrimination)-0.1 max(Discrimination)+0.1])
R1 = corr(Photometry_Discrimination,Discrimination);        % Pearson correlation
text(0,0,strcat('Pearson corr, R=',string(R1)),'FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')


if l==1
   Group1_stats=CorrFF_Meanall_p(:,2)./CorrFF_Meanall_p(:,1);
   r1=R1;
   n1=length(filelist);
elseif l==2
    Group2_stats=CorrFF_Meanall_p(:,2)./CorrFF_Meanall_p(:,1);
    r2=R1;
   n2=length(filelist);
     % Fisher r-to-z transformation
    z1 = atanh(r1);
    z2 = atanh(r2);

    % Standard error
    SE = sqrt(1/(n1-3) + 1/(n2-3));

    % Z statistic
    z_stat = (z1 - z2) / SE;

    % Two-tailed p-value
    p_value = 2 * (1 - normcdf(abs(z_stat), 0, 1))
end

   end
end

   %% save image
if DeltaFFFreezCorr==1
   cd(directorySave)
if mBeRFPNorm==1
    print('-depsc','-painters','summary_DFmBeRFP_Freezing_Corr');
saveas(gcf,'summary_DFmBeRFP_Freezing_Corr','png')
else
print('-depsc','-painters','summary_DFF_Freezing_Corr');
saveas(gcf,'summary_DFF_Freezing_Corr','png')
end
end


%% plot transient features against freezing, but only if transients were previously analyzed with the FindPeaks script
DeltaFFFreezCorr=input('1=plot correlation of transient kinetics with Freezing during sound; 0=none')
if DeltaFFFreezCorr==1
    GroupSelection=input('1=plot transients for group 1, 2= group 2')
    if GroupSelection==1
        cd(directorynew1)
    elseif GroupSelection==2
        cd(directorynew1)
    end
   figure('Position',[100 100 1200 1200])
   
       filelist=dir('*ret_photometryAnalysis.mat');
     filelist2=dir('*FindPeaks.mat');
    AmpPeak=[];
    AmpMean=[];
       FreqMean=[];
     MeanAmpMean=zeros(length(filelist),1);
    MeanAmpPeak=zeros(length(filelist),1);
    MeanFreqPeak=zeros(length(filelist),1);
    MeanFreqMean=zeros(length(filelist),1);
    MeanAmp=zeros(length(filelist),1);
    MeanFreq=zeros(length(filelist),1);
    
    for k=1:length(filelist)
        load(filelist(k).name)
        load(filelist2(k).name)
        AmpMean=[AmpMean;nanmean(TA_Paired_Amp(:,901:1800),2)];
        AmpPeak=[AmpPeak,max(TA_Paired_Amp(:,901:1800)')];
        FreqMean=[FreqMean,mean(TA_Paired_Freq(:,901:1800)')];
        MeanAmpMean(k)=nanmean(nanmean(TA_Paired_Amp(:,901:1800)));
        MeanAmpPeak(k)=nanmean(max(TA_Paired_Amp(:,901:1800)'));
        MeanFreqPeak(k)=nanmean(max(TA_Paired_Freq(:,901:1800)'));
        MeanFreqMean(k)=mean(mean(TA_Paired_Freq(:,901:1800)'));
        MeanAmp(k)=nanmean(PSPAmp);
        MeanFreq(k)=mean(PSPfreq1s);
    end
    AmpMean(isnan(AmpMean)) = 0;
    AmpPeak(isnan(AmpPeak)) = 0;
    AmpPeak=AmpPeak';
    FreqMean=FreqMean';
    
if GroupSelection==1
        CorrFF_Meanall_p=CorrFF_Meanall_p_Group1;
        CorrFF_all_p=CorrFF_all_p_Group1;
    elseif GroupSelection==2
        CorrFF_Meanall_p=CorrFF_Meanall_p;
        CorrFF_all_p=CorrFF_all_p;
end

subplot(4,4,1);hold on;
plot(CorrFF_Meanall_p(:,2),MeanAmpMean,'.','Color',[0.3 0.7 0.7])
ylabel('DeltaFF [%]')
xlabel('Freezing [%]')
title(strcat('mean Transient Amp - mean '))
axis([0 100 0 40])
regress=fit(CorrFF_Meanall_p(:,2),MeanAmpMean,'poly1');
plot(regress(1:100),'Color',[0.7 0.3 0.7])
R1 = corr(CorrFF_Meanall_p(:,2),MeanAmpMean);        % Pearson correlation
text(1,38,strcat('Pearson corr, R=',string(R1)),'FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')
%text(1,19,'Pearson corr & regression','FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')

subplot(4,4,2);hold on;
plot(CorrFF_Meanall_p(:,2),MeanAmpPeak,'.','Color',[0.3 0.7 0.7])
ylabel('DeltaFF [%]')
xlabel('Freezing [%]')
title(strcat('mean Transient Amp - peak '))
axis([0 100 0 40])
regress=fit(CorrFF_Meanall_p(:,2),MeanAmpPeak,'poly1');
plot(regress(1:100),'Color',[0.7 0.3 0.7])
R1 = corr(CorrFF_Meanall_p(:,2),MeanAmpPeak);        % Pearson correlation
text(1,38,strcat('Pearson corr, R=',string(R1)),'FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')
%text(1,19,'Pearson corr & regression','FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')

subplot(4,4,3);hold on;
plot(CorrFF_Meanall_p(:,2),MeanFreqPeak,'.','Color',[0.3 0.7 0.7])
ylabel('Frequency [Hz]')
xlabel('Freezing [%]')
title(strcat('mean Transient Freq - peak '))
axis([0 100 0 1.2])
regress=fit(CorrFF_Meanall_p(:,2),MeanFreqPeak,'poly1');
plot(regress(1:100),'Color',[0.7 0.3 0.7])
R1 = corr(CorrFF_Meanall_p(:,2),MeanFreqPeak);        % Pearson correlation
text(1,1.18,strcat('Pearson corr, R=',string(R1)),'FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')
%text(1,19,'Pearson corr & regression','FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')

subplot(4,4,4);hold on;
plot(CorrFF_Meanall_p(:,2),MeanFreqMean,'.','Color',[0.3 0.7 0.7])
ylabel('Frequency [Hz]')
xlabel('Freezing [%]')
title(strcat('mean Transient Freq - mean '))
axis([0 100 0 0.1])
regress=fit(CorrFF_Meanall_p(:,2),MeanFreqMean,'poly1');
plot(regress(1:100),'Color',[0.7 0.3 0.7])
R1 = corr(CorrFF_Meanall_p(:,2),MeanFreqMean);        % Pearson correlation
text(1,0.08,strcat('Pearson corr, R=',string(R1)),'FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')
%text(1,19,'Pearson corr & regression','FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')


subplot(4,4,5);hold on;
plot(CorrFF_Meanall_p(:,2),MeanFreq,'.','Color',[0.3 0.7 0.7])
ylabel('Frequency [Hz]')
xlabel('Freezing [%]')
title(strcat('mean Transient Freq - whole trace '))
axis([0 100 0 0.1])
regress=fit(CorrFF_Meanall_p(:,2),MeanFreq,'poly1');
plot(regress(1:100),'Color',[0.7 0.3 0.7])
R1 = corr(CorrFF_Meanall_p(:,2),MeanFreq);        % Pearson correlation
text(1,0.08,strcat('Pearson corr, R=',string(R1)),'FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')
%text(1,19,'Pearson corr & regression','FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')

subplot(4,4,6);hold on;
plot(CorrFF_Meanall_p(:,2),MeanAmp,'.','Color',[0.3 0.7 0.7])
ylabel('DeltaFF [%]')
xlabel('Freezing [%]')
title(strcat('mean Transient Amp - whole trace '))
axis([0 100 0 40])
regress=fit(CorrFF_Meanall_p(:,2),MeanAmp,'poly1');
plot(regress(1:100),'Color',[0.7 0.3 0.7])
R1 = corr(CorrFF_Meanall_p(:,2),MeanAmp);        % Pearson correlation
text(1,38,strcat('Pearson corr, R=',string(R1)),'FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')
%text(1,19,'Pearson corr & regression','FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')

subplot(4,4,9);hold on;
plot(CorrFF_all_p(:,2),AmpPeak,'.','Color',[0.3 0.7 0.7])
ylabel('DeltaFF [%]')
xlabel('Freezing [%]')
title(strcat('Transient Amp - peak during CS+ '))
axis([0 100 0 80])
regress=fit(CorrFF_all_p(:,2),AmpPeak,'poly1');
plot(regress(1:100),'Color',[0.7 0.3 0.7])
R1 = corr(CorrFF_all_p(:,2),AmpPeak);        % Pearson correlation
text(1,38,strcat('Pearson corr, R=',string(R1)),'FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')
%text(1,19,'Pearson corr & regression','FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')

subplot(4,4,11);hold on;
plot(CorrFF_all_p(:,2),FreqMean,'.','Color',[0.3 0.7 0.7])
ylabel('Frequency [Hz]')
xlabel('Freezing [%]')
title(strcat('Transient Freq - CS+ '))
axis([0 100 0 0.2])
regress=fit(CorrFF_all_p(:,2),FreqMean,'poly1');
plot(regress(1:100),'Color',[0.7 0.3 0.7])
R1 = corr(CorrFF_all_p(:,2),FreqMean);        % Pearson correlation
text(1,0.18,strcat('Pearson corr, R=',string(R1)),'FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')
%text(1,19,'Pearson corr & regression','FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')

subplot(4,4,10);hold on;
plot(CorrFF_all_p(:,2),AmpMean,'.','Color',[0.3 0.7 0.7])
ylabel('DeltaFF [%]')
xlabel('Freezing [%]')
title(strcat('Transient Amp - mean during CS+ '))
axis([0 100 0 80])
regress=fit(CorrFF_all_p(:,2),AmpMean,'poly1');
plot(regress(1:100),'Color',[0.7 0.3 0.7])
R1 = corr(CorrFF_all_p(:,2),AmpMean);        % Pearson correlation
text(1,38,strcat('Pearson corr, R=',string(R1)),'FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')
%text(1,19,'Pearson corr & regression','FontSize',8,'Color',[0.7 0.3 0.7],'FontName','Arial')


cd(directorySave)
print('-depsc','-painters','summary_Transient_Freezing_Corr');
saveas(gcf,'summary_Transient_Freezing_Corr','png')

end
