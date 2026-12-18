%code written by the MelzerLab and published in Heimbach et al 2026

%% add path
addpath('S:\MelzerLab\Lab\MatlabScripts');

%% variables
close all
    clear
followup=input('1 = single CELL analysis and FOLLOWUP, 2 = ONLY FOLLOWUP')
Rstime=50000;
totalNumSweeps=1;
Experiment=1;
noise=20e-12;
rise=0.000000000035;%set the rise limit;decrease if too many electrical artefacts from the pump or phone are detected!
PSCtype=-1;%-1 for EPSCs, 1 for IPSCs
PSC_EI=input('1 = EPSCs, 0 = IPSCs')
if PSC_EI==0
    PSC_I=input('Did you record with high Cl-? Yes=1; No=0')
    if PSC_I==0
        PSCtype=1;
    end
end

gR=[];
gG=[];

GPCRtype=input('1 = predicted Gi pathway, 2 = Gs pathway, 3 = astro effect');
if GPCRtype==2
    Gstart=511;%previously 421; then after 7.5 min, now after 8.5
    Gend=690;%previously 720; now 11.5min
elseif GPCRtype == 1
    Gstart=331;
    Gend=450;
elseif GPCRtype==3
    Gstart=511;%starting at min 8.5
    Gend=630;%ending at min 10.5
end

%% define folder
if followup==1
    [filename,directory]=uigetfile;%select recording to be analyzed
cd(directory)
load(filename);
end
%% load traces
if followup==1
    startrecording=input('What is the number of the first series recorded for this experiment?');%79;
    %washinstart=input('Trace number for peptide application')
    %washinstart=(washinstart-startrecording)+1;
    washinstart=37;
    endrecording=input('what is the last series?')

j=0;
X=[];
for k=startrecording:endrecording;
ME=0;
    for i=1:totalNumSweeps
        try
            t=eval(strcat('Trace_',num2str(Experiment),'_',num2str(k),'_',num2str(i),'_1'));
        catch ME
            
        end
        if ME==0
            t=eval(strcat('Trace_',num2str(Experiment),'_',num2str(k),'_',num2str(i),'_1'));
            t=t(:,2);
            j=j+1;
            X(:,j)=t;
        else
            disp('Warning: number of sweeps is smaller:')
            disp(i-1)
            break
        end
    end
end
end

%% calculate series resistance of every trace
if followup==1
close all
fill([Rstime,Rstime+46,Rstime+46,Rstime],[0 0 -2*10^-9 -2*10^-9],'g','FaceAlpha',0.3,'EdgeAlpha',0)
hold on 
plot(X)
axis([49970 50080 -3*10^-9 2*10^-9])
pause(0.5)
Rstimeok=input('Rs calculation period ok? 0 if yes, enter value where Rs calculation starts if not.')
if Rstimeok==0
else
    Rstime=Rstimeok
end

Rs=((zeros(1,length(X(1,:)))-0.010)./(min(X(Rstime:Rstime+46,:))-median(X(Rstime-50:Rstime,:))))/1000000;%series resistance in Ohm: -10mV/amplitude
Rscheck=length(Rs)
end
%% concatenate traces
if followup==1
    concatenatedoriginal=[];
for i=1:size(X,2)
concatenatedoriginal=[concatenatedoriginal,X(1:50000,i)'];
end
end
%% determine noise
if followup==1
    figure; plot(concatenatedoriginal);hold on; title('determine noise level')
pause(0.5)
PSCthreshold=0;

while PSCthreshold==0
noise=input('How big is noise (in pA) - default = 20e-12')

% find PSCs
concatenated=zeros(1,length(concatenatedoriginal));
concatenatedAmp=zeros(1,length(concatenatedoriginal));
concatenatedoriginal=concatenatedoriginal*PSCtype;
[value,time]=findpeaks(concatenatedoriginal(21:length(concatenatedoriginal)-11));
time=time+20;
for i=1:length(time);
    if PSC_EI==0
        if time(i)>100 & time(i)<(length(concatenatedoriginal)-150)...
            & (concatenatedoriginal(time(i))-min(concatenatedoriginal((time(i)-40):time(i))))>noise...
            & (concatenatedoriginal(time(i))-min(concatenatedoriginal((time(i)-25):time(i))))>(noise/2)...
            & (concatenatedoriginal(time(i))-min(concatenatedoriginal(time(i):(time(i)+50))))>(noise/2)...
            & (concatenatedoriginal(time(i))-median(concatenatedoriginal(time(i)-100:(time(i)+150))))>(noise/2)...
            & (concatenatedoriginal(time(i)+1)-median(concatenatedoriginal(time(i)-100:(time(i)+150))))>(noise/2)...
            & (concatenatedoriginal(time(i)+2)-median(concatenatedoriginal(time(i)-100:(time(i)+150))))>(noise/2)...
            & concatenatedoriginal(time(i))>concatenatedoriginal((time(i)-20):(time(i)-1))...
            & concatenatedoriginal(time(i))>concatenatedoriginal((time(i)+1):(time(i)+20))...
            & concatenatedoriginal(time(i))-min(concatenatedoriginal((time(i)):time(i)+2))<rise...%this is to reduce artifacts
            %& concatenatedoriginal(time(i))-min(concatenatedoriginal((time(i)-3):time(i)))<rise%this is to reduce artifacts
             concatenated(time(i))=1;
             concatenatedAmp(time(i))=concatenatedoriginal(time(i))-min(concatenatedoriginal(time(i)-50:time(i)-20))+(noise/2);
             %& (concatenatedoriginal(time(i))-min(concatenatedoriginal(time(i):(time(i)+5))))>(noise/5)...
        end
    else
        if time(i)>200 & time(i)<(length(concatenatedoriginal)-300)...
            & (concatenatedoriginal(time(i))-min(concatenatedoriginal((time(i)-80):time(i))))>noise...
            & (concatenatedoriginal(time(i))-min(concatenatedoriginal((time(i)-50):time(i))))>(noise/2)...
            & (concatenatedoriginal(time(i))-min(concatenatedoriginal(time(i):(time(i)+100))))>(noise/2)...
            & (concatenatedoriginal(time(i))-median(concatenatedoriginal(time(i)-200:(time(i)+300))))>(noise/2)...
            & (concatenatedoriginal(time(i)+1)-median(concatenatedoriginal(time(i)-200:(time(i)+300))))>(noise/2)...
            & (concatenatedoriginal(time(i)+2)-median(concatenatedoriginal(time(i)-200:(time(i)+300))))>(noise/2)...
            & concatenatedoriginal(time(i))>concatenatedoriginal((time(i)-40):(time(i)-1))...
            & concatenatedoriginal(time(i))>=concatenatedoriginal((time(i)+1):(time(i)+40))...
            & concatenatedoriginal(time(i))-min(concatenatedoriginal((time(i)):time(i)+2))<rise...%this is to reduce artifacts
            %& concatenatedoriginal(time(i))-min(concatenatedoriginal((time(i)-3):time(i)))<rise%this is to reduce artifacts
             concatenated(time(i))=1;
             concatenatedAmp(time(i))=concatenatedoriginal(time(i))-min(concatenatedoriginal(time(i)-100:time(i)-20))+(noise/2);
             %& (concatenatedoriginal(time(i))-min(concatenatedoriginal(time(i):(time(i)+5))))>(noise/5)...
        end
    end

end
for i=1:(length(concatenated)-1);
    if concatenated(i+1)==1;
        concatenated(i)=0;
    end
end

% plot the PSC peaks
close all
plot(concatenatedoriginal,'-k');hold on
plot(find(concatenated),concatenatedoriginal(find(concatenated)),'*r')
pause(0.5)
PSCthreshold=input('type 1 if ok; 0 if need to adjust')
if PSCthreshold==0
    concatenatedoriginal=concatenatedoriginal*PSCtype;
end
end
end
%% calculate frequencies
if followup==1
    [PSPtime]=find(concatenated);
%PSPfreq1s (calculates PSP freq in 1 min bins, shifting each by 1 sec)
PSPfreq1s=zeros(1,length(concatenated)/10000);
for i=(1:10000:(length(concatenated))-9999);
    PSPfreq1s((i+9999)/10000)=sum(concatenated(i:(i+9999)));
end

%PSPfreq10s
PSPfreq10s=zeros(1,(length(concatenated)-90000)/10000);
for i=(1:10000:(length(concatenated)-99999));
    PSPfreq10s((i+9999)/10000)=rdivide(sum(concatenated(i:(i+99999))),10);
end

%PSPfreq20s
PSPfreq20s=zeros(1,(length(concatenated)-190000)/10000);
for i=1:10000:(length(concatenated)-199999);
    PSPfreq20s((i+9999)/10000)=rdivide(sum(concatenated(i:(i+199999))),20);
end

%PSPfreq1min:
PSPfreq1min=zeros(1,((length(concatenated)-590000)/10000));
for i=(1:10000:(length(concatenated)-599999));
    PSPfreq1min((i+9999)/10000)=rdivide(sum(concatenated(i:(i+599999))),60);
end
end
%% cacluate amplitudes
%PSPfreq1min:
if followup==1
    PSPAmp20s=zeros(1,(length(concatenated)-90000)/10000);
for i=(1:10000:(length(concatenated)-199999));
    if sum(concatenated(i:(i+199999)))>0
    PSPAmp20s((i+9999)/10000)=sum(concatenatedAmp(i:(i+199999)))/sum(concatenated(i:(i+199999)))*1000000000000;%in pA
    end
end
end
%% save image
if followup==1
    close all
figure('Position',[100 100 700 700],'Color',[1 1 1])
subplot(3,3,3,'XTickLabel',[0:2:j],'XTick',[1:24:j]);hold on;title('Rs')
plot(Rs(1:Rscheck),'k-');hold on
plot([0,Rscheck],[mean(Rs(13:48))*0.75,mean(Rs(13:48))*0.75],'r-')
plot([0,Rscheck],[mean(Rs(13:48))*1.25,mean(Rs(13:48))*1.25],'g-') %for 25% deviation (change to 0.8 and 1.2 for 20%)
plot([washinstart,washinstart+24],[min(Rs)*0.8-1 min(Rs)*0.8-1],'g-','LineWidth',2)
xlabel('min')
ylabel('Series resistance [MOhm]')
axis([0 Rscheck (round(min(Rs)*0.8)-2) (round(max(Rs)*1.2)+2)])

% subplot(3,3,1,'XTickLabel',[0:2:20],'XTick',[1:1200000:12000000]);hold on;title('PSC freq 1s')
% plot(concatenated,'k-');hold on
% plot([washinstart*50000,(washinstart*50000)+(24*50000)],[min(concatenated)*0.8-1 min(concatenated)*0.8-1],'g-','LineWidth',2)
% xlabel('min')
% ylabel('freq')
% axis([0 Rscheck*50000 (round(min(concatenated)*0.8)-2) (round(max(concatenated)*1.2)+2)])

subplot(3,3,1,'XTickLabel',[0:2:20],'XTick',[1:1200000:12000000]);hold on;title('amplitude')
plot(concatenatedAmp*1000000000000,'k-');hold on
plot([washinstart*50000,(washinstart*50000)+(24*50000)],[min(concatenatedAmp*1000000000000)*0.8-1 min(concatenatedAmp*1000000000000)*0.8-1],'g-','LineWidth',2)
xlabel('min')
ylabel('Amp [pA]')
axis([0 Rscheck*50000 (round(min(concatenatedAmp*1000000000000)*0.8)-2) (round(max(concatenatedAmp*1000000000000)*1.2)+2)])



subplot(3,3,4,'XTickLabel',[0:2:j*5],'XTick',[1:24*5:j*5]);hold on;title('PSC freq 1s')
plot(PSPfreq1s,'k-');hold on
plot([washinstart*5,(washinstart*5)+(24*5)],[min(PSPfreq1s)*0.8-1 min(PSPfreq1s)*0.8-1],'g-','LineWidth',2)
xlabel('min')
ylabel('freq')
axis([0 Rscheck*5 (round(min(PSPfreq1s)*0.8)-2) (round(max(PSPfreq1s)*1.2)+2)])

subplot(3,3,5,'XTickLabel',[0:2:j*5],'XTick',[1:24*5:j*5]);hold on;title('PSC freq 10s')
plot(PSPfreq10s,'k-');hold on
plot([washinstart*5,(washinstart*5)+(24*5)],[min(PSPfreq10s)*0.8-1 min(PSPfreq10s)*0.8-1],'g-','LineWidth',2)
xlabel('min')
ylabel('freq')
axis([0 Rscheck*5 (round(min(PSPfreq10s)*0.8)-2) (round(max(PSPfreq10s)*1.2)+2)])

subplot(3,3,6,'XTickLabel',[0:2:j*5],'XTick',[1:24*5:j*5]);hold on;title('PSC freq 20s')
plot(PSPfreq20s,'k-');hold on
plot([washinstart*5,(washinstart*5)+(24*5)],[min(PSPfreq20s)*0.8-1 min(PSPfreq20s)*0.8-1],'g-','LineWidth',2)
xlabel('min')
ylabel('freq')
axis([0 Rscheck*5 (round(min(PSPfreq20s)*0.8)-2) (round(max(PSPfreq20s)*1.2)+2)])

subplot(3,3,7,'XTickLabel',[0:2:j*5],'XTick',[1:24*5:j*5]);hold on;title('PSC freq 60s')
plot(PSPfreq1min,'k-');hold on
plot([washinstart*5,(washinstart*5)+(24*5)],[min(PSPfreq1min)*0.8-1 min(PSPfreq1min)*0.8-1],'g-','LineWidth',2)
xlabel('min')
ylabel('freq')
axis([0 Rscheck*5 (round(min(PSPfreq1min)*0.8)-2) (round(max(PSPfreq1min)*1.2)+2)])

subplot(3,3,8,'XTickLabel',[0:2:j*5],'XTick',[1:24*5:j*5]);hold on;title('PSC Amp 20s')
plot(PSPAmp20s,'k-');hold on
plot([washinstart*5,(washinstart*5)+(24*5)],[min(PSPAmp20s)*0.8 min(PSPAmp20s)*0.8],'g-','LineWidth',2)
xlabel('min')
ylabel('Amp (pA)')
axis([0 Rscheck*5 (round(min(PSPAmp20s)*0.8)) (round(max(PSPAmp20s)*1.2))])
end
%% save variables and image
if followup==1
    saveas(gcf,strcat(filename(1:length(filename)-4),'_',num2str(startrecording),'_analysis'),'png')
print('-depsc','-painters',strcat(filename(1:length(filename)-4),'_',num2str(startrecording),'_analysis'));
save(strcat(filename(1:length(filename)-4),'_',num2str(startrecording),'_analysis'),'filename','directory','Rs','PSPfreq1s','PSPfreq10s','PSPfreq20s','PSPfreq1min','PSPAmp20s','noise','Rscheck','startrecording','X','Rstime','concatenated','concatenatedoriginal');
end

%% run followup

disp('select the folder that has the subfolders for peptide and ctrl and any drug you like')

%select folder and load data
directorynew=uigetdir;%select the folder that has the two subfolders 'peptide' and 'ctrl'

cd(directorynew)

if followup==1
peptide=input('type 1 if you want to save this here, type 0 if not')
if peptide==1
    directorySave=uigetdir
    cd(directorySave);
    save(strcat(filename(1:length(filename)-4),'_',num2str(startrecording),'_analysis'),'filename','directory','Rs','PSPfreq1s','PSPfreq10s','PSPfreq20s','PSPfreq1min','PSPAmp20s','noise','Rscheck','startrecording','X','Rstime');
end
end

 cd(directorynew)

%% make followup figure
try
 delete('summary.eps')
delete('summary.png')
end

close all
figure('Position',[100 100 700 700],'Color',[1 1 1])

filelistFolder=dir;
filelistFolder = filelistFolder([filelistFolder.isdir]);
for p=1:size(filelistFolder,1)-2
filelistFolder2(p).name=filelistFolder(p+2).name(3:end);
end

for p=1:size(filelistFolder,1)-2
o=[1,0,1,0,1,0,1,0,1,0,1,0,1];
    colorcode=[0.4*(o(p)) max(min(-0.2+(p/(size(filelistFolder,1)-3)),1),0) min(1.5-(p/(size(filelistFolder,1)-2)),1)]; 
    cd(strcat(directorynew,'/',filelistFolder(p+2).name));
    GraphLabel=filelistFolder2(p).name;
    minPSP=15*60;



filelist=dir('*analysis.mat');
if length(filelist)>1
    PSPfreq20sall=zeros(15*60,length(filelist));
    PSPAmp20sall=zeros(15*60,length(filelist));
    MeanBL=zeros(length(filelist),51050);
    MeanCNO=zeros(length(filelist),51050);
         for i=1:length(filelist)
            load(filelist(i).name)
            PSPfreq20sall(1:min(length(PSPfreq20s),15*60),i)=PSPfreq20s(1:min(length(PSPfreq20s),15*60))';
            PSPAmp20sall(1:min(length(PSPAmp20s),15*60),i)=PSPAmp20s(1:min(length(PSPAmp20s),15*60))';
            minPSP=min(minPSP,length(PSPfreq20s));
            MeanBL(i,:)=mean(X(:,1:36)');
            MeanCNO(i,:)=mean(X(:,Gstart/60*12:Gstart/60*12)');
         end
        PSPfreq20sall=PSPfreq20sall(1:minPSP,:);
        PSPAmp20sall=PSPAmp20sall(1:minPSP,:);

        subplot(3,2,1,'XTickLabel',[0:2:15],'XTick',[1:120:900]);hold on;title('PSC freq 20s bin')
        text(10,35-(p*4),GraphLabel,"FontSize",8,"Color",colorcode)
        stdX=std(PSPfreq20sall')/sqrt(size(PSPfreq20sall,2));
        for k=1:minPSP-1
            errBoxY = [mean(PSPfreq20sall(k,:))-stdX(k),mean(PSPfreq20sall(k,:))+stdX(k), mean(PSPfreq20sall(k+1,:))+stdX(k+1),mean(PSPfreq20sall(k+1,:))-stdX(k+1)];
            errBoxX=[k,k,k+1,k+1];
                fill(errBoxX',errBoxY',colorcode,'FaceAlpha',0.1,'EdgeAlpha',0)
        end
        plot(mean(PSPfreq20sall'),'-','Color',colorcode,'LineWidth',0.5)
        plot([181,300],[min(PSPfreq20sall(:)) min(PSPfreq20sall(:))],'g-','LineWidth',2)
        xlabel('min')
        ylabel('freq')
        
        subplot(3,2,3,'XTickLabel',[0:2:15],'XTick',[1:120:900]);hold on;title('PSC freq 20s bin')
        PSPfreq20sNorm=PSPfreq20sall;
        for i=1:length(filelist)
            PSPfreq20sNorm(:,i)=(PSPfreq20sall(:,i)/mean(PSPfreq20sall(1:160,i))*100)-100;%normalize to first 3 min minus 20sec bc of the binning
        end
        stdX=std(PSPfreq20sNorm')/sqrt(size(PSPfreq20sNorm,2));
        for k=1:minPSP-1
            errBoxY = [mean(PSPfreq20sNorm(k,:))-stdX(k),mean(PSPfreq20sNorm(k,:))+stdX(k), mean(PSPfreq20sNorm(k+1,:))+stdX(k+1),mean(PSPfreq20sNorm(k+1,:))-stdX(k+1)];
            errBoxX=[k,k,k+1,k+1];
                fill(errBoxX',errBoxY',colorcode,'FaceAlpha',0.1,'EdgeAlpha',0)
        end
        plot(mean(PSPfreq20sNorm'),'-','Color',colorcode,'LineWidth',0.5)
        plot([181,300],[min(PSPfreq20sNorm(:)) min(PSPfreq20sNorm(:))],'g-','LineWidth',2)
        xlabel('min')
        ylabel('freq norm')


        subplot(3,2,2,'XTickLabel',[0:2:15],'XTick',[1:120:900]);hold on;title('PSC Amp 20s bin')
        stdX=std(PSPAmp20sall')/sqrt(size(PSPAmp20sall,2));
        for k=1:minPSP-1
            errBoxY = [mean(PSPAmp20sall(k,:))-stdX(k),mean(PSPAmp20sall(k,:))+stdX(k), mean(PSPAmp20sall(k+1,:))+stdX(k+1),mean(PSPAmp20sall(k+1,:))-stdX(k+1)];
            errBoxX=[k,k,k+1,k+1];
                fill(errBoxX',errBoxY',colorcode,'FaceAlpha',0.1,'EdgeAlpha',0)
        end
        plot(mean(PSPAmp20sall'),'-','Color',colorcode,'LineWidth',0.5)
        plot([181,300],[min(PSPAmp20sall(:)) min(PSPAmp20sall(:))],'g-','LineWidth',2)
        xlabel('min')
        ylabel('Amp [pA]')

        subplot(3,2,4,'XTickLabel',[0:2:15],'XTick',[1:120:900]);hold on;title('PSC Amp 20s bin')
        PSPAmp20sNorm=PSPAmp20sall;
        for i=1:length(filelist)
            PSPAmp20sNorm(:,i)=(PSPAmp20sall(:,i)/mean(PSPAmp20sall(1:160,i))*100)-100;%normalize to first 3 min minus 20sec bc of the binning
        end
        stdX=std(PSPAmp20sNorm')/sqrt(size(PSPAmp20sNorm,2));
        for k=1:minPSP-1
            errBoxY = [mean(PSPAmp20sNorm(k,:))-stdX(k),mean(PSPAmp20sNorm(k,:))+stdX(k), mean(PSPAmp20sNorm(k+1,:))+stdX(k+1),mean(PSPAmp20sNorm(k+1,:))-stdX(k+1)];
            errBoxX=[k,k,k+1,k+1];
                fill(errBoxX',errBoxY',colorcode,'FaceAlpha',0.1,'EdgeAlpha',0)
        end
        plot(mean(PSPAmp20sNorm'),'-','Color',colorcode,'LineWidth',0.5)
        plot([181,300],[min(PSPAmp20sNorm(:)) min(PSPAmp20sNorm(:))],'g-','LineWidth',2)
        xlabel('min')
        ylabel('Amp norm')

MeanBLDelta=MeanBL;
subplot(3,2,5); hold on
plot(mean(MeanBLDelta(:,1:51050)),'-','Color',colorcode,'LineWidth',1)
ylabel('Amp [pA]')
text(1,-10,GraphLabel,"FontSize",8,"Color",colorcode)
axis([0 51050 -0.00000000004 0.00000000001])

MeanDelta=MeanCNO(:,1:51050);
for k=1:size(MeanDelta,1)
MeanDelta(k,:)=movmean(MeanCNO(k,:)-MeanBL(k,:),10);
end
MeanDelta=MeanDelta(:,1:10:end);
subplot(3,2,6); hold on
 stdX=std(MeanDelta)/sqrt(size(MeanDelta,1));
        for k=1:size(MeanDelta,2)-1
            errBoxY = [mean(MeanDelta(:,k))-stdX(k),mean(MeanDelta(:,k))+stdX(k), mean(MeanDelta(:,k+1))+stdX(k+1),mean(MeanDelta(:,k+1))-stdX(k+1)];
            errBoxX=[k,k,k+1,k+1];
                fill(errBoxX',errBoxY',colorcode,'FaceAlpha',0.1,'EdgeAlpha',0)
        end
plot(mean(MeanDelta),'-','Color',colorcode,'LineWidth',1)
ylabel('Amp [pA]')
text(1,-10,GraphLabel,"FontSize",8,"Color",colorcode)
axis([0 5105 -0.00000000006 0.00000000001])


        
    

% statistics
if p==1
    if size(PSPAmp20sall,2)>2
    gR=mean(PSPAmp20sNorm(Gstart:Gend,:));
    gG=mean(PSPfreq20sNorm(Gstart:Gend,:));
    end
end

if p>1
if size(PSPAmp20sall,2)>2 & length(gR)>2
    h=mean(PSPAmp20sNorm(Gstart:Gend,:));
    subplot(3,2,4); hold on
    plot([Gstart,Gend],[80 80],':k')
    plot([Gstart,Gend],[110 110],':k')
    plot([Gstart,Gstart],[80 110],':k')
    plot([Gend,Gend],[80 110],':k')

    disp('stats for amplitude')
    pShapiroWilkg=swtestSarah(gR,0.05);%Shapiro-Wilk test tests for normal distribution
    pShapiroWilkh=swtestSarah(h,0.05);%Shapiro-Wilk test tests for normal distribution
[~,pEqualVariance]=vartest2(gR,h);
        if pShapiroWilkg<=0.05 & pShapiroWilkh<=0.05;%if one of the two or both is non normally distributed
            disp('Mann-Whitney U')
            testStatistics='MannWhitneyU';
                [pAmp,U,~,~]=mwwtestSarah(gR,h)%Mann-Whitney U if at least one group is non-parametric and variance is equal
               sdX=[prctile(gR,25),prctile(gR,75),prctile(h,25),prctile(h,75)]
             MX=[median(gR),median(h)]
             if pEqualVariance<0.05 %if variance is unequal
                disp('Variance is unequal and data are non-parametric! Does it make sense to transform the data???')
            end
         elseif pEqualVariance>0.05
            disp('ttest for equal variance')
            testStatistics='ttest';
            [~,pAmp,~,stats]=ttest2(gR,h)%%if both groups are parametric and variance is euqal, use t-test
            sdX=[std(gR)/sqrt(length(gR)),std(h)/sqrt(length(h))]
            MX=[mean(gR),mean(h)]
        else
            disp('ttest for unequal variance')
            testStatistics='ttest';
            [~,pAmp,~,stats]=ttest2(gR,h,'Vartype','unequal')%unequal variance
            sdX=[std(gR)/sqrt(length(gR)),std(h)/sqrt(length(h))]
            MX=[mean(gR),mean(h)]       
        end
            if pAmp<=0.001
                text(Gstart,110,'***','Color','k','FontSize',12)
            elseif pAmp<=0.01
                text(Gstart,110,'**','Color','k','FontSize',12)
            elseif pAmp<=0.05
                text(Gstart,110,'*','Color','k','FontSize',12)
            elseif pAmp>0.05
                text(Gstart,110,'n.s.','Color','k','FontSize',12)
            end
end

if size(PSPfreq20sall,2)>2 & length(gG)>2
    h=mean(PSPfreq20sNorm(Gstart:Gend,:));
    subplot(3,2,3); hold on
    plot([Gstart,Gend],[min(PSPfreq20sNorm(:)) min(PSPfreq20sNorm(:))],':k')
    plot([Gstart,Gend],[180 180],':k')
    plot([Gstart,Gstart],[min(PSPfreq20sNorm(:)) 180],':k')
    plot([Gend,Gend],[min(PSPfreq20sNorm(:)) 180],':k')
disp('stats for frequency')
        pShapiroWilkg=swtestSarah(gG,0.05);%Shapiro-Wilk test tests for normal distribution
        pShapiroWilkh=swtestSarah(h,0.05);%Shapiro-Wilk test tests for normal distribution
        [~,pEqualVariance]=vartest2(gG,h);
        if pShapiroWilkg<=0.05 & pShapiroWilkh<=0.05;%if one of the two or both is non normally distributed
            disp('Mann-Whitney U')
            testStatistics='MannWhitneyU';
            [pFreq,U,~,~]=mwwtestSarah(gG,h)%Mann-Whitney U if at least one group is non-parametric and variance is equal
             sdX=[prctile(gG,25),prctile(gG,75),prctile(h,25),prctile(h,75)]
             MX=[median(gG),median(h)]
             if pEqualVariance<0.05 %if variance is unequal
                disp('Variance is unequal and data are non-parametric! Does it make sense to transform the data???')
            end
        elseif pEqualVariance>0.05
            disp('ttest for equal variance')
            testStatistics='ttest';
            [~,pFreq,~,stats]=ttest2(gG,h)%%if both groups are parametric and variance is euqal, use t-test
            sdX=[std(gG)/sqrt(length(gG)),std(h)/sqrt(length(h))]
            MX=[mean(gG),mean(h)]
        else
            disp('ttest for unequal variance')
            testStatistics='ttest';
            [~,pFreq,~,stats]=ttest2(gG,h,'Vartype','unequal')%unequal variance
            sdX=[std(gG)/sqrt(length(gG)),std(h)/sqrt(length(h))]
            MX=[mean(gG),mean(h)]       
        end
  
            if pFreq<=0.001
                text(Gstart,180,'***','Color','k','FontSize',12)
            elseif pFreq<=0.01
                text(Gstart,180,'**','Color','k','FontSize',12)
            elseif pFreq<=0.05
                text(Gstart,180,'*','Color','k','FontSize',12)
            elseif pFreq>0.05
                text(Gstart,180,'n.s.','Color','k','FontSize',12)
            end
        end
end
end
end

%% bonferroni correction
pMatrix=[pFreq,pAmp];
s=size(pMatrix);
if max(s)>1;
if isvector(pMatrix)
    if size(pMatrix,1)>1
       pMatrix=pMatrix'; 
    end
    [sorted_p sort_ids]=sort(pMatrix);    
end
[dummy, unsort_ids]=sort(sort_ids); %indices to return sorted_p to pvalues order
m=length(sorted_p); %number of p values
mult_fac=m:-1:1;
cor_p_sorted=sorted_p.*mult_fac;%the smallest p value is multiplied by number of tests, the second smalles is multiplied by number of tests -1 etc
for i=2:m
    cor_p_sorted(i)=max(cor_p_sorted(i-1:i));%Bonferroni-Holm adjusted p-value; if the value that was originally one rank smaller is now larger, the current p will be the same as the previous
end 
corrected_p=cor_p_sorted(unsort_ids);
corrected_p=reshape(corrected_p,s);
for i=1:length(corrected_p);
    if corrected_p(i)>1
        corrected_p(i)=1;
    end
end
disp('the following are the Bonferroni-Holm corrected p-values for freq and amp')
pMatrix_Bonferroni=corrected_p
end

%% save summary
cd(directorynew)
saveas(gcf,'summary','png')
print('-depsc','-painters','summary');

%% Shapiro Wilk test
function [pValue,H,W] = swtestSarah(x, alpha)
%SWTEST Shapiro-Wilk parametric hypothesis test of composite normality.
%   [H, pValue, SWstatistic] = SWTEST(X, ALPHA) performs the
%   Shapiro-Wilk test to determine if the null hypothesis of
%   composite normality is a reasonable assumption regarding the
%   population distribution of a random sample X. The desired significance 
%   level, ALPHA, is an optional scalar input (default = 0.05).
%
%   The Shapiro-Wilk and Shapiro-Francia null hypothesis is: 
%   "X is normal with unspecified mean and variance."
%
%   This is an omnibus test, and is generally considered relatively
%   powerful against a variety of alternatives.
%   Shapiro-Wilk test is better than the Shapiro-Francia test for
%   Platykurtic sample. Conversely, Shapiro-Francia test is better than the
%   Shapiro-Wilk test for Leptokurtic samples.
%
%   When the series 'X' is Leptokurtic, SWTEST performs the Shapiro-Francia
%   test, else (series 'X' is Platykurtic) SWTEST performs the
%   Shapiro-Wilk test.
% 
%    [H, pValue, SWstatistic] = SWTEST(X, ALPHA)
%
% Inputs:
%   X - a vector of deviates from an unknown distribution. The observation
%     number must exceed 3 and less than 5000.
%
% Optional inputs:
%   ALPHA - The significance level for the test (default = 0.05).
%  
% Outputs:
%  SWstatistic - The test statistic (non normalized).
%
%   pValue - is the p-value, or the probability of observing the given
%     result by chance given that the null hypothesis is true. Small values
%     of pValue cast doubt on the validity of the null hypothesis.
%
%     H = 0 => Do not reject the null hypothesis at significance level ALPHA.
%     H = 1 => Reject the null hypothesis at significance level ALPHA.
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                Copyright (c) 17 March 2009 by Ahmed Ben Sada          %
%                 Department of Finance, IHEC Sousse - Tunisia           %
%                       Email: ahmedbensaida@yahoo.com                   %
%                    $ Revision 3.0 $ Date: 18 Juin 2014 $               %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%
% References:
%
% - Royston P. "Remark AS R94", Applied Statistics (1995), Vol. 44,
%   No. 4, pp. 547-551.
%   AS R94 -- calculates Shapiro-Wilk normality test and P-value
%   for sample sizes 3 <= n <= 5000. Handles censored or uncensored data.
%   Corrects AS 181, which was found to be inaccurate for n > 50.
%   Subroutine can be found at: http://lib.stat.cmu.edu/apstat/R94
%
% - Royston P. "A pocket-calculator algorithm for the Shapiro-Francia test
%   for non-normality: An application to medicine", Statistics in Medecine
%   (1993a), Vol. 12, pp. 181-184.
%
% - Royston P. "A Toolkit for Testing Non-Normality in Complete and
%   Censored Samples", Journal of the Royal Statistical Society Series D
%   (1993b), Vol. 42, No. 1, pp. 37-43.
%
% - Royston P. "Approximating the Shapiro-Wilk W-test for non-normality",
%   Statistics and Computing (1992), Vol. 2, pp. 117-119.
%
% - Royston P. "An Extension of Shapiro and Wilk's W Test for Normality
%   to Large Samples", Journal of the Royal Statistical Society Series C
%   (1982a), Vol. 31, No. 2, pp. 115-124.
%

%
% Ensure the sample data is a VECTOR.
%

if numel(x) == length(x)
    x  =  x(:);               % Ensure a column vector.
else
    error(' Input sample ''X'' must be a vector.');
end

%
% Remove missing observations indicated by NaN's and check sample size.
%

x  =  x(~isnan(x));

if length(x) < 3
   error(' Sample vector ''X'' must have at least 3 valid observations.');
end

if length(x) > 5000
    warning('Shapiro-Wilk test might be inaccurate due to large sample size ( > 5000).');
end

%
% Ensure the significance level, ALPHA, is a 
% scalar, and set default if necessary.
%

if (nargin >= 2) && ~isempty(alpha)
   if ~isscalar(alpha)
      error(' Significance level ''Alpha'' must be a scalar.');
   end
   if (alpha <= 0 || alpha >= 1)
      error(' Significance level ''Alpha'' must be between 0 and 1.'); 
   end
else
   alpha  =  0.05;
end

% First, calculate the a's for weights as a function of the m's
% See Royston (1992, p. 117) and Royston (1993b, p. 38) for details
% in the approximation.

x       =   sort(x); % Sort the vector X in ascending order.
n       =   length(x);
mtilde  =   norminv(((1:n)' - 3/8) / (n + 1/4));
weights =   zeros(n,1); % Preallocate the weights.

if kurtosis(x) > 3
    
    % The Shapiro-Francia test is better for leptokurtic samples.
    
    weights =   1/sqrt(mtilde'*mtilde) * mtilde;

    %
    % The Shapiro-Francia statistic W' is calculated to avoid excessive
    % rounding errors for W' close to 1 (a potential problem in very
    % large samples).
    %

    W   =   (weights' * x)^2 / ((x - mean(x))' * (x - mean(x)));

    % Royston (1993a, p. 183):
    nu      =   log(n);
    u1      =   log(nu) - nu;
    u2      =   log(nu) + 2/nu;
    mu      =   -1.2725 + (1.0521 * u1);
    sigma   =   1.0308 - (0.26758 * u2);

    newSFstatistic  =   log(1 - W);

    %
    % Compute the normalized Shapiro-Francia statistic and its p-value.
    %

    NormalSFstatistic =   (newSFstatistic - mu) / sigma;
    
    % Computes the p-value, Royston (1993a, p. 183).
    pValue   =   1 - normcdf(NormalSFstatistic, 0, 1);
    
else
    
    % The Shapiro-Wilk test is better for platykurtic samples.

    c    =   1/sqrt(mtilde'*mtilde) * mtilde;
    u    =   1/sqrt(n);

    % Royston (1992, p. 117) and Royston (1993b, p. 38):
    PolyCoef_1   =   [-2.706056 , 4.434685 , -2.071190 , -0.147981 , 0.221157 , c(n)];
    PolyCoef_2   =   [-3.582633 , 5.682633 , -1.752461 , -0.293762 , 0.042981 , c(n-1)];

    % Royston (1992, p. 118) and Royston (1993b, p. 40, Table 1)
    PolyCoef_3   =   [-0.0006714 , 0.0250540 , -0.39978 , 0.54400];
    PolyCoef_4   =   [-0.0020322 , 0.0627670 , -0.77857 , 1.38220];
    PolyCoef_5   =   [0.00389150 , -0.083751 , -0.31082 , -1.5861];
    PolyCoef_6   =   [0.00303020 , -0.082676 , -0.48030];

    PolyCoef_7   =   [0.459 , -2.273];

    weights(n)   =   polyval(PolyCoef_1 , u);
    weights(1)   =   -weights(n);
    
    if n > 5
        weights(n-1) =   polyval(PolyCoef_2 , u);
        weights(2)   =   -weights(n-1);
    
        count  =   3;
        phi    =   (mtilde'*mtilde - 2 * mtilde(n)^2 - 2 * mtilde(n-1)^2) / ...
                (1 - 2 * weights(n)^2 - 2 * weights(n-1)^2);
    else
        count  =   2;
        phi    =   (mtilde'*mtilde - 2 * mtilde(n)^2) / ...
                (1 - 2 * weights(n)^2);
    end
        
    % Special attention when n = 3 (this is a special case).
    if n == 3
        % Royston (1992, p. 117)
        weights(1)  =   1/sqrt(2);
        weights(n)  =   -weights(1);
        phi = 1;
    end

    %
    % The vector 'WEIGHTS' obtained next corresponds to the same coefficients
    % listed by Shapiro-Wilk in their original test for small samples.
    %

    weights(count : n-count+1)  =  mtilde(count : n-count+1) / sqrt(phi);

    %
    % The Shapiro-Wilk statistic W is calculated to avoid excessive rounding
    % errors for W close to 1 (a potential problem in very large samples).
    %

    W   =   (weights' * x) ^2 / ((x - mean(x))' * (x - mean(x)));

    %
    % Calculate the normalized W and its significance level (exact for
    % n = 3). Royston (1992, p. 118) and Royston (1993b, p. 40, Table 1).
    %

    newn    =   log(n);

    if (n >= 4) && (n <= 11)
    
        mu      =   polyval(PolyCoef_3 , n);
        sigma   =   exp(polyval(PolyCoef_4 , n));    
        gam     =   polyval(PolyCoef_7 , n);
    
        newSWstatistic  =   -log(gam-log(1-W));
    
    elseif n > 11
    
        mu      =   polyval(PolyCoef_5 , newn);
        sigma   =   exp(polyval(PolyCoef_6 , newn));
    
        newSWstatistic  =   log(1 - W);
    
    elseif n == 3
        mu      =   0;
        sigma   =   1;
        newSWstatistic  =   0;
    end

    %
    % Compute the normalized Shapiro-Wilk statistic and its p-value.
    %

    NormalSWstatistic   =   (newSWstatistic - mu) / sigma;
    
    % NormalSWstatistic is referred to the upper tail of N(0,1),
    % Royston (1992, p. 119).
    pValue       =   1 - normcdf(NormalSWstatistic, 0, 1);
    
    % Special attention when n = 3 (this is a special case).
    if n == 3
        pValue  =   6/pi * (asin(sqrt(W)) - asin(sqrt(3/4)));
        % Royston (1982a, p. 121)
    end
    
end

%
% To maintain consistency with existing Statistics Toolbox hypothesis
% tests, returning 'H = 0' implies that we 'Do not reject the null 
% hypothesis at the significance level of alpha' and 'H = 1' implies 
% that we 'Reject the null hypothesis at significance level of alpha.'
%

H  = (alpha >= pValue);
end

function [p2,U,mr1,mr2]=mwwtestSarah(x1,x2)
%modified by Sarah to only output p-value for a two-tailed test (if
%difference, it can go in either direction, not possible to predict which
%group is larger), U-statistic (if sample sizes are different, this U-value
%represents the smaller of them), mean rank sum for both samples (mr1, mr2).
%Mann-Whitney-Wilcoxon non parametric test for two unpaired groups.
%This file execute the non parametric Mann-Whitney-Wilcoxon test to evaluate the
%difference between unpaired samples. If the number of combinations is less than
%20000, the algorithm calculates the exact ranks distribution; else it 
%uses a normal distribution approximation. The result is not different from
%RANKSUM MatLab function, but there are more output informations.
%There is an alternative formulation of this test that yields a statistic
%commonly denoted by U. Also the U statistic is computed.
%
% Syntax: 	STATS=MWWTEST(X1,X2)
%      
%     Inputs:
%           X1 and X2 - data vectors. 
%     Outputs:
%           - T and U values and p-value when exact ranks distribution is used.
%           - T and U values, mean, standard deviation, Z value, and p-value when
%           normal distribution is used.
%        If STATS nargout was specified the results will be stored in the STATS
%        struct.
%
%      Example: 
%
%         X1=[181 183 170 173 174 179 172 175 178 176 158 179 180 172 177];
% 
%         X2=[168 165 163 175 176 166 163 174 175 173 179 180 176 167 176];
%
%           Calling on Matlab the function: mwwtest(X1,X2)
%
%           Answer is:
%
% MANN-WHITNEY-WILCOXON TEST
% ---------------------------------------------------------------------------
%                                   Group 1         Group 2
% numerosity                		15              15
% Sum of Ranks (W)                  270.0           195.0
% Mean rank                         18.0            13.0
% Test variable (U)                 75.0            150.0
% ---------------------------------------------------------------------------
% Sample size is large enough to use the normal distribution approximation
% Mean                                      112.5
% Standard deviation corrected for ties     24.0474
% Z corrected for continuity        1.5386          1.5386
% p-value (1-tailed)                        0.06195
% p-value (2-tailed)                        0.12389
% ---------------------------------------------------------------------------
%
%           Created by Giuseppe Cardillo
%           giuseppe.cardillo-edta@poste.it
%
% To cite this file, this would be an appropriate format:
% Cardillo G. (2009). MWWTEST: Mann-Whitney-Wilcoxon non parametric test for two unpaired samples.
% http://www.mathworks.com/matlabcentral/fileexchange/25830

%Input Error handling
if ~isvector(x1) || ~isvector(x2)
   error('MWWTEST requires vector rather than matrix data.');
end 
if ~all(isfinite(x1)) || ~all(isnumeric(x1)) || ~all(isfinite(x2)) || ~all(isnumeric(x2))
    error('Warning: all X1 and X2 values must be numeric and finite')
end

%set the basic parameter
n1=length(x1); n2=length(x2); NP=n1*n2; N=n1+n2; N1=N+1; k=min([n1 n2]);

[A,B]=tiedrank([x1(:); x2(:)]); %compute the ranks and the ties
R1=A(1:n1); R2=A(n1+1:end); 
T1=sum(R1); T2=sum(R2);
U1=NP+(n1*(n1+1))/2-T1; U2=NP-U1;
tr=repmat('-',1,75); %set the divisor
% disp('MANN-WHITNEY-WILCOXON TEST')
% disp(tr)
% fprintf('\t\t\t\tGroup 1\t\tGroup 2\n')
% fprintf('numerosity\t\t\t%i\t\t%i\n',n1,n2)
% fprintf('Sum of Ranks (W)\t\t%0.1f\t\t%0.1f\n',T1,T2)
% fprintf('Mean rank\t\t\t%0.1f\t\t%0.1f\n',T1/n1,T2/n2)
% fprintf('Test variable (U)\t\t%0.1f\t\t%0.1f\n',U1,U2)
% disp(tr)
% if nargout
%     STATS.n=[n1 n2];
%     STATS.W=[T1 T2];
%     STATS.mr=[T1/n1 T2/n2];
%     STATS.U=[U1 U2];
% end    
mr1=T1/n1;
mr2=T2/n2;
U=min([U1,U2]);
if round(exp(gammaln(N1)-gammaln(k+1)-gammaln(N1-k))) > 20000
    mU=NP/2;
    if B==0
        sU=realsqrt(NP*N1/12);
    else
        sU=realsqrt((NP/(N^2-N))*((N^3-N-2*B)/12));
    end
    Z1=(abs(U1-mU)-0.5)/sU; Z2=(abs(U2-mU)-0.5)/sU; 
    p=1-normcdf(Z1); %p-value
%     disp('Sample size is large enough to use the normal distribution approximation')
%     fprintf('Mean\t\t\t\t\t%0.1f\n',mU)
%     if B==0
%         fprintf('Standard deviation\t\t\t%0.4f\n',sU)
%     else
%         fprintf('Standard deviation corrected for ties\t%0.4f\n',sU)
%     end
%     fprintf('Z corrected for continuity\t%0.4f\t\t%0.4f\n',Z1,Z2)
%     fprintf('p-value (1-tailed)\t\t\t%0.5f\n',p)
%     fprintf('p-value (2-tailed)\t\t\t%0.5f\n',2*p)
%     if nargout
%         STATS.method='Normal approximation';
%         STATS.mU=mU;
%         STATS.sU=sU;
%         STATS.Z=Z1;
%         STATS.p=[p 2*p];
%     end
else
%     disp('Sample size is small enough to use the exact Mann-Whitney-Wilcoxon distribution')
    if n1<=n2
        w=T1;
    else
        w=T2;
    end
    pdf=sum(nchoosek(A,k),2);
    P = [sum(pdf<=w) sum(pdf>=w)]./length(pdf);
    p = min(P);
%     fprintf('Test variable (W)\t\t\t%0.1f\n',w)
%     fprintf('p-value (1-tailed)\t\t\t%0.5f\n',p)
%     fprintf('p-value (2-tailed)\t\t\t%0.5f\n',2*p)
%     if nargout
%         STATS.method='Exact distribution';
%         STATS.T=w;
%         STATS.p=[p 2*p];
%     end
end
p2=2*p;
% disp(tr)
% disp(' ')
end
