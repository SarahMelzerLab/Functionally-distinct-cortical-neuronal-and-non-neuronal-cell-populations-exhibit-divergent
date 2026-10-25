clearvars
close all

% prompt user to select folder with data
[directory]=uigetdir;%select video to be analyzed
filename = 'Followup'
% define parameters
soundduration = 30; % in seconds
samplerate = 30; % in Hz
startbuffer = 30; % in seconds
endbuffer = 30; % in seconds
videolength = (samplerate*60*60);
retrieval=input('type1 if this is the retrieval day, otherwise 0')
%% get files

cd(directory)
filelist = dir('*.mat');
N = length(filelist);
trials = [15]
% Initialize variables
paired_1 = zeros(N,2700); 
paired_2 = zeros(N,2700);
paired_3 = zeros(N,2700); 
paired_4 = zeros(N,2700);
paired_5 = zeros(N,2700); 
paired_6 = zeros(N,2700);
paired_7 = zeros(N,2700); 
paired_8 = zeros(N,2700);
paired_9 = zeros(N,2700);
paired_10 = zeros(N,2700); 
paired_11 = zeros(N,2700);
paired_12 = zeros(N,2700); 
paired_13 = zeros(N,2700);
paired_14 = zeros(N,2700); 
paired_15 = zeros(N,2700);

unpaired_1 = zeros(N,2700); 
unpaired_2 = zeros(N,2700);
unpaired_3 = zeros(N,2700); 
unpaired_4 = zeros(N,2700);
unpaired_5 = zeros(N,2700); 
unpaired_6 = zeros(N,2700);
unpaired_7 = zeros(N,2700); 
unpaired_8 = zeros(N,2700);
unpaired_9 = zeros(N,2700);
unpaired_10 = zeros(N,2700); 
unpaired_11 = zeros(N,2700);
unpaired_12 = zeros(N,2700); 
unpaired_13 = zeros(N,2700);
unpaired_14 = zeros(N,2700); 
unpaired_15 = zeros(N,2700);

DeltaFF=zeros(length(filelist),videolength);

for i=1:length(filelist)
 load(filelist(i).name)
paired_1(i,:) = TAsound1start(1,:); 
paired_2(i,:) = TAsound1start(2,:);
paired_3(i,:) = TAsound1start(3,:); 
paired_4(i,:) = TAsound1start(4,:);
paired_5(i,:) = TAsound1start(5,:); 
paired_6(i,:) = TAsound1start(6,:);
paired_7(i,:) = TAsound1start(7,:); 
paired_8(i,:) = TAsound1start(8,:);
paired_9(i,:) = TAsound1start(9,:);
paired_10(i,:) = TAsound1start(10,:); 
paired_11(i,:) = TAsound1start(11,:);
paired_12(i,:) = TAsound1start(12,:); 
paired_13(i,:) = TAsound1start(13,:);
paired_14(i,:) = TAsound1start(14,:); 
paired_15(i,:) = TAsound1start(15,:);

%same for unpaired sound
unpaired_1(i,:) = TAsound2start(1,:); 
unpaired_2(i,:) = TAsound2start(2,:);
unpaired_3(i,:) = TAsound2start(3,:); 
unpaired_4(i,:) = TAsound2start(4,:);
unpaired_5(i,:) = TAsound2start(5,:); 
unpaired_6(i,:) = TAsound2start(6,:);
unpaired_7(i,:) = TAsound2start(7,:); 
unpaired_8(i,:) = TAsound2start(8,:);
unpaired_9(i,:) = TAsound2start(9,:);
unpaired_10(i,:) = TAsound2start(10,:); 
unpaired_11(i,:) = TAsound2start(11,:);
unpaired_12(i,:) = TAsound2start(12,:); 
unpaired_13(i,:) = TAsound2start(13,:);
unpaired_14(i,:) = TAsound2start(14,:); 
unpaired_15(i,:) = TAsound2start(15,:);


DeltaFF(i,:)=DeltaFF
end

%% stuff for the maximum response
% Time indices for the first 10 seconds after the sound starts
sound_start_idx = 901; % starting index of the sound
first_10sec_idx = sound_start_idx:(sound_start_idx + 10 * samplerate - 1);

% Initialize variables to store maximum values for paired sound
max_sound_paired_1 = max(paired_1(:, first_10sec_idx), [], 2);
max_sound_paired_2 = max(paired_2(:, first_10sec_idx), [], 2);
max_sound_paired_3 = max(paired_3(:, first_10sec_idx), [], 2);
max_sound_paired_4 = max(paired_4(:, first_10sec_idx), [], 2);
max_sound_paired_5 = max(paired_5(:, first_10sec_idx), [], 2);
max_sound_paired_6 = max(paired_6(:, first_10sec_idx), [], 2);
max_sound_paired_7 = max(paired_7(:, first_10sec_idx), [], 2);
max_sound_paired_8 = max(paired_8(:, first_10sec_idx), [], 2);
max_sound_paired_9 = max(paired_9(:, first_10sec_idx), [], 2);
max_sound_paired_10 = max(paired_10(:, first_10sec_idx), [], 2);
max_sound_paired_11 = max(paired_11(:, first_10sec_idx), [], 2);
max_sound_paired_12 = max(paired_12(:, first_10sec_idx), [], 2);
max_sound_paired_13 = max(paired_13(:, first_10sec_idx), [], 2);
max_sound_paired_14 = max(paired_14(:, first_10sec_idx), [], 2);
max_sound_paired_15 = max(paired_15(:, first_10sec_idx), [], 2);

% Initialize variables to store maximum values for unpaired sound
max_sound_unpaired_1 = max(unpaired_1(:, first_10sec_idx), [], 2);
max_sound_unpaired_2 = max(unpaired_2(:, first_10sec_idx), [], 2);
max_sound_unpaired_3 = max(unpaired_3(:, first_10sec_idx), [], 2);
max_sound_unpaired_4 = max(unpaired_4(:, first_10sec_idx), [], 2);
max_sound_unpaired_5 = max(unpaired_5(:, first_10sec_idx), [], 2);
max_sound_unpaired_6 = max(unpaired_6(:, first_10sec_idx), [], 2);
max_sound_unpaired_7 = max(unpaired_7(:, first_10sec_idx), [], 2);
max_sound_unpaired_8 = max(unpaired_8(:, first_10sec_idx), [], 2);
max_sound_unpaired_9 = max(unpaired_9(:, first_10sec_idx), [], 2);
max_sound_unpaired_10 = max(unpaired_10(:, first_10sec_idx), [], 2);
max_sound_unpaired_11 = max(unpaired_11(:, first_10sec_idx), [], 2);
max_sound_unpaired_12 = max(unpaired_12(:, first_10sec_idx), [], 2);
max_sound_unpaired_13 = max(unpaired_13(:, first_10sec_idx), [], 2);
max_sound_unpaired_14 = max(unpaired_14(:, first_10sec_idx), [], 2);
max_sound_unpaired_15 = max(unpaired_15(:, first_10sec_idx), [], 2);

% Initialize arrays to store the mean and SEM maximum values
mean_max_values = zeros(1, 15);
sem_max_values = zeros(1, 15);

% Calculate the mean and SEM of the maximum values for the sound onset
mean_max_values(1) = mean(max_sound_paired_1);
sem_max_values(1) = std(max_sound_paired_1) / sqrt(length(max_sound_paired_1));

mean_max_values(2) = mean(max_sound_paired_2);
sem_max_values(2) = std(max_sound_paired_2) / sqrt(length(max_sound_paired_2));

mean_max_values(3) = mean(max_sound_paired_3);
sem_max_values(3) = std(max_sound_paired_3) / sqrt(length(max_sound_paired_3));

mean_max_values(4) = mean(max_sound_paired_4);
sem_max_values(4) = std(max_sound_paired_4) / sqrt(length(max_sound_paired_4));

mean_max_values(5) = mean(max_sound_paired_5);
sem_max_values(5) = std(max_sound_paired_5) / sqrt(length(max_sound_paired_5));

mean_max_values(6) = mean(max_sound_paired_6);
sem_max_values(6) = std(max_sound_paired_6) / sqrt(length(max_sound_paired_6));

mean_max_values(7) = mean(max_sound_paired_7);
sem_max_values(7) = std(max_sound_paired_7) / sqrt(length(max_sound_paired_7));

mean_max_values(8) = mean(max_sound_paired_8);
sem_max_values(8) = std(max_sound_paired_8) / sqrt(length(max_sound_paired_8));

mean_max_values(9) = mean(max_sound_paired_9);
sem_max_values(9) = std(max_sound_paired_9) / sqrt(length(max_sound_paired_9));

mean_max_values(10) = mean(max_sound_paired_10);
sem_max_values(10) = std(max_sound_paired_10) / sqrt(length(max_sound_paired_10));

mean_max_values(11) = mean(max_sound_paired_11);
sem_max_values(11) = std(max_sound_paired_11) / sqrt(length(max_sound_paired_11));

mean_max_values(12) = mean(max_sound_paired_12);
sem_max_values(12) = std(max_sound_paired_12) / sqrt(length(max_sound_paired_12));

mean_max_values(13) = mean(max_sound_paired_13);
sem_max_values(13) = std(max_sound_paired_13) / sqrt(length(max_sound_paired_13));

mean_max_values(14) = mean(max_sound_paired_14);
sem_max_values(14) = std(max_sound_paired_14) / sqrt(length(max_sound_paired_14));

mean_max_values(15) = mean(max_sound_paired_15);
sem_max_values(15) = std(max_sound_paired_15) / sqrt(length(max_sound_paired_15));

% Initialize arrays to store the mean and SEM maximum values for unpaired data
mean_max_unpaired_values = zeros(1, 15);
sem_max_unpaired_values = zeros(1, 15);

% Calculate the mean and SEM of the maximum values for the sound onset for unpaired data
mean_max_unpaired_values(1) = mean(max_sound_unpaired_1);
sem_max_unpaired_values(1) = std(max_sound_unpaired_1) / sqrt(length(max_sound_unpaired_1));

mean_max_unpaired_values(2) = mean(max_sound_unpaired_2);
sem_max_unpaired_values(2) = std(max_sound_unpaired_2) / sqrt(length(max_sound_unpaired_2));

mean_max_unpaired_values(3) = mean(max_sound_unpaired_3);
sem_max_unpaired_values(3) = std(max_sound_unpaired_3) / sqrt(length(max_sound_unpaired_3));

mean_max_unpaired_values(4) = mean(max_sound_unpaired_4);
sem_max_unpaired_values(4) = std(max_sound_unpaired_4) / sqrt(length(max_sound_unpaired_4));

mean_max_unpaired_values(5) = mean(max_sound_unpaired_5);
sem_max_unpaired_values(5) = std(max_sound_unpaired_5) / sqrt(length(max_sound_unpaired_5));

mean_max_unpaired_values(6) = mean(max_sound_unpaired_6);
sem_max_unpaired_values(6) = std(max_sound_unpaired_6) / sqrt(length(max_sound_unpaired_6));

mean_max_unpaired_values(7) = mean(max_sound_unpaired_7);
sem_max_unpaired_values(7) = std(max_sound_unpaired_7) / sqrt(length(max_sound_unpaired_7));

mean_max_unpaired_values(8) = mean(max_sound_unpaired_8);
sem_max_unpaired_values(8) = std(max_sound_unpaired_8) / sqrt(length(max_sound_unpaired_8));

mean_max_unpaired_values(9) = mean(max_sound_unpaired_9);
sem_max_unpaired_values(9) = std(max_sound_unpaired_9) / sqrt(length(max_sound_unpaired_9));

mean_max_unpaired_values(10) = mean(max_sound_unpaired_10);
sem_max_unpaired_values(10) = std(max_sound_unpaired_10) / sqrt(length(max_sound_unpaired_10));

mean_max_unpaired_values(11) = mean(max_sound_unpaired_11);
sem_max_unpaired_values(11) = std(max_sound_unpaired_11) / sqrt(length(max_sound_unpaired_11));

mean_max_unpaired_values(12) = mean(max_sound_unpaired_12);
sem_max_unpaired_values(12) = std(max_sound_unpaired_12) / sqrt(length(max_sound_unpaired_12));

mean_max_unpaired_values(13) = mean(max_sound_unpaired_13);
sem_max_unpaired_values(13) = std(max_sound_unpaired_13) / sqrt(length(max_sound_unpaired_13));

mean_max_unpaired_values(14) = mean(max_sound_unpaired_14);
sem_max_unpaired_values(14) = std(max_sound_unpaired_14) / sqrt(length(max_sound_unpaired_14));

mean_max_unpaired_values(15) = mean(max_sound_unpaired_15);
sem_max_unpaired_values(15) = std(max_sound_unpaired_15) / sqrt(length(max_sound_unpaired_15));

% Define the indices for the shock (5 seconds before to 5 seconds after the sound stops)
pre_sound_end = 900 + soundduration * samplerate - 5 * samplerate; % 5 seconds before sound ends
post_sound_end = 900 + soundduration * samplerate + 5 * samplerate; % 5 seconds after sound ends

% Initialize arrays for the shock
max_end_sound_paired_1 = zeros(size(paired_1, 1), 1);
max_end_sound_paired_2 = zeros(size(paired_2, 1), 1);
max_end_sound_paired_3 = zeros(size(paired_3, 1), 1);
max_end_sound_paired_4 = zeros(size(paired_4, 1), 1);
max_end_sound_paired_5 = zeros(size(paired_5, 1), 1);
max_end_sound_paired_6 = zeros(size(paired_6, 1), 1);
max_end_sound_paired_7 = zeros(size(paired_7, 1), 1);
max_end_sound_paired_8 = zeros(size(paired_8, 1), 1);
max_end_sound_paired_9 = zeros(size(paired_9, 1), 1);
max_end_sound_paired_10 = zeros(size(paired_10, 1), 1);
max_end_sound_paired_11 = zeros(size(paired_11, 1), 1);
max_end_sound_paired_12 = zeros(size(paired_12, 1), 1);
max_end_sound_paired_13 = zeros(size(paired_13, 1), 1);
max_end_sound_paired_14 = zeros(size(paired_14, 1), 1);
max_end_sound_paired_15 = zeros(size(paired_15, 1), 1);

% Calculate the maximum values for each trial during the shock
for i = 1:size(paired_1, 1)
    max_end_sound_paired_1(i) = max(paired_1(i, pre_sound_end:post_sound_end));
    max_end_sound_paired_2(i) = max(paired_2(i, pre_sound_end:post_sound_end));
    max_end_sound_paired_3(i) = max(paired_3(i, pre_sound_end:post_sound_end));
    max_end_sound_paired_4(i) = max(paired_4(i, pre_sound_end:post_sound_end));
    max_end_sound_paired_5(i) = max(paired_5(i, pre_sound_end:post_sound_end));
    max_end_sound_paired_6(i) = max(paired_6(i, pre_sound_end:post_sound_end));
    max_end_sound_paired_7(i) = max(paired_7(i, pre_sound_end:post_sound_end));
    max_end_sound_paired_8(i) = max(paired_8(i, pre_sound_end:post_sound_end));
    max_end_sound_paired_9(i) = max(paired_9(i, pre_sound_end:post_sound_end));
    max_end_sound_paired_10(i) = max(paired_10(i, pre_sound_end:post_sound_end));
    max_end_sound_paired_11(i) = max(paired_11(i, pre_sound_end:post_sound_end));
    max_end_sound_paired_12(i) = max(paired_12(i, pre_sound_end:post_sound_end));
    max_end_sound_paired_13(i) = max(paired_13(i, pre_sound_end:post_sound_end));
    max_end_sound_paired_14(i) = max(paired_14(i, pre_sound_end:post_sound_end));
    max_end_sound_paired_15(i) = max(paired_15(i, pre_sound_end:post_sound_end));
end

% Calculate the mean and SEM for the new interval
mean_end_max_values = zeros(1, 15);
sem_end_max_values = zeros(1, 15);

mean_end_max_values(1) = mean(max_end_sound_paired_1);
sem_end_max_values(1) = std(max_end_sound_paired_1) / sqrt(length(max_end_sound_paired_1));

mean_end_max_values(2) = mean(max_end_sound_paired_2);
sem_end_max_values(2) = std(max_end_sound_paired_2) / sqrt(length(max_end_sound_paired_2));

mean_end_max_values(3) = mean(max_end_sound_paired_3);
sem_end_max_values(3) = std(max_end_sound_paired_3) / sqrt(length(max_end_sound_paired_3));

mean_end_max_values(4) = mean(max_end_sound_paired_4);
sem_end_max_values(4) = std(max_end_sound_paired_4) / sqrt(length(max_end_sound_paired_4));

mean_end_max_values(5) = mean(max_end_sound_paired_5);
sem_end_max_values(5) = std(max_end_sound_paired_5) / sqrt(length(max_end_sound_paired_5));

mean_end_max_values(6) = mean(max_end_sound_paired_6);
sem_end_max_values(6) = std(max_end_sound_paired_6) / sqrt(length(max_end_sound_paired_6));

mean_end_max_values(7) = mean(max_end_sound_paired_7);
sem_end_max_values(7) = std(max_end_sound_paired_7) / sqrt(length(max_end_sound_paired_7));

mean_end_max_values(8) = mean(max_end_sound_paired_8);
sem_end_max_values(8) = std(max_end_sound_paired_8) / sqrt(length(max_end_sound_paired_8));

mean_end_max_values(9) = mean(max_end_sound_paired_9);
sem_end_max_values(9) = std(max_end_sound_paired_9) / sqrt(length(max_end_sound_paired_9));

mean_end_max_values(10) = mean(max_end_sound_paired_10);
sem_end_max_values(10) = std(max_end_sound_paired_10) / sqrt(length(max_end_sound_paired_10));

mean_end_max_values(11) = mean(max_end_sound_paired_11);
sem_end_max_values(11) = std(max_end_sound_paired_11) / sqrt(length(max_end_sound_paired_11));

mean_end_max_values(12) = mean(max_end_sound_paired_12);
sem_end_max_values(12) = std(max_end_sound_paired_12) / sqrt(length(max_end_sound_paired_12));

mean_end_max_values(13) = mean(max_end_sound_paired_13);
sem_end_max_values(13) = std(max_end_sound_paired_13) / sqrt(length(max_end_sound_paired_13));

mean_end_max_values(14) = mean(max_end_sound_paired_14);
sem_end_max_values(14) = std(max_end_sound_paired_14) / sqrt(length(max_end_sound_paired_14));

mean_end_max_values(15) = mean(max_end_sound_paired_15);
sem_end_max_values(15) = std(max_end_sound_paired_15) / sqrt(length(max_end_sound_paired_15));

%% plot 
close all
x = 1:15; % Define x-values for the trials
% Compute the global minimum and maximum of DeltaFF
minDeltaFF = min(DeltaFF(:)); % Find the minimum value in the entire matrix
maxDeltaFF = max(DeltaFF(:)); % Find the maximum value in the entire matrix

figure('Position',[50,80,1300,1100])

% Reaction to sound 1-5, CS+, sensor
subplot(4,2,1,'XTick',1:300:2700,'XTickLabel',-30:10:60); hold on
paired_1_5=[unpaired_1;paired_2;paired_3;paired_4;paired_5]
mean_paired_1_5 = mean(paired_1_5); % compute mean of first 5 rows
std_paired_1_5 = std(paired_1_5,0,1); % compute SD across columns of first 5 rows
fill([901,901,900+(soundduration*30),900+(soundduration*30)],[minDeltaFF,300,300,minDeltaFF],[0.9294, 0.6902, 0.7882],'EdgeColor','none','FaceAlpha',0.3);
%fill([x, fliplr(x)], [upper_bound, fliplr(lower_bound)], [0.8 0.8 0.8], 'LineStyle', 'none');
plot(paired_1_5','Color',[0.6 0.6 0.6]); plot((mean_paired_1_5),'k','LineWidth',2)
axis('tight')
ylim([-15 50]);
xlabel('time after paired sound start [sec]'); ylabel('DF/F [%]');
title('trials 1-5, paired sound')
    
    % Reaction to sound 1-5, CS-, sensor
subplot(4,2,3,'XTick',1:300:2700,'XTickLabel',-30:10:60); hold on
unpaired_1_5=[unpaired_1;unpaired_2;unpaired_3;unpaired_4;unpaired_5]
mean_unpaired_1_5 = mean(unpaired_1_5); % compute mean of first 5 rows
std_unpaired_1_5 = std(unpaired_1_5,0,1); % compute SD across columns of first 5 rows
fill([901,901,900+(soundduration*30),900+(soundduration*30)],[minDeltaFF,300,300,minDeltaFF],[0.7529, 0.9294, 0.8078],'EdgeColor','none','FaceAlpha',0.3);
%fill([x, fliplr(x)], [upper_bound, fliplr(lower_bound)], [0.8 0.8 0.8], 'LineStyle', 'none');
plot(unpaired_1_5','Color',[0.6 0.6 0.6]); plot((mean_unpaired_1_5),'k','LineWidth',2)
axis('tight')
ylim([-15 50]);
xlabel('time after unpaired sound start [sec]'); ylabel('DF/F [%]');
title('trials 1-5, unpaired sound')

    %Reaction sound 11-15, CS-, sensor
        
subplot(4,2,4,'XTick',1:300:2700,'XTickLabel',-30:10:60); hold on
unpaired_11_15=[unpaired_11;unpaired_12;unpaired_13;unpaired_14;unpaired_15]
mean_unpaired_11_15 = mean(unpaired_11_15); % compute mean of first 5 rows
std_unpaired_11_15 = std(unpaired_11_15,0,1); % compute SD across columns of first 5 rows
fill([901,901,900+(soundduration*30),900+(soundduration*30)],[minDeltaFF,300,300,minDeltaFF],[0.7529, 0.9294, 0.8078],'EdgeColor','none','FaceAlpha',0.3);
%fill([x, fliplr(x)], [upper_bound, fliplr(lower_bound)], [0.8 0.8 0.8], 'LineStyle', 'none');
plot(unpaired_11_15','Color',[0.6 0.6 0.6]); plot((mean_unpaired_11_15),'k','LineWidth',2)
axis('tight')
ylim([-15 50]);
xlabel('time after unpaired sound start [sec]'); ylabel('DF/F [%]');
title('trials 11-15, unpaired sound')

    %reaction sound 11-15, CS+, sensor
   
subplot(4,2,2,'XTick',1:300:2700,'XTickLabel',-30:10:60); hold on
paired_11_15=[paired_11;paired_12;paired_13;paired_14;paired_15]
mean_paired_11_15 = mean(paired_11_15); % compute mean of first 5 rows
std_paired_11_15 = std(paired_11_15,0,1); % compute SD across columns of first 5 rows
fill([901,901,900+(soundduration*30),900+(soundduration*30)],[minDeltaFF,300,300,minDeltaFF],[0.9294, 0.6902, 0.7882],'EdgeColor','none','FaceAlpha',0.3);
%fill([x, fliplr(x)], [upper_bound, fliplr(lower_bound)], [0.8 0.8 0.8], 'LineStyle', 'none');
plot(paired_11_15','Color',[0.6 0.6 0.6]); plot((mean_paired_11_15),'k','LineWidth',2)
axis('tight')
ylim([-15 50]);
xlabel('time after paired sound start [sec]'); ylabel('DF/F [%]');
title('trials 11-15, paired sound')
    
    
subplot(4, 2, [5 8]); hold on;

% Plot the mean maximum values for the paired sound
plot(1:15, mean_max_values, '-o', 'Color',[0.8, 0.2, 0.4], 'LineWidth', 2);

% Plot the mean maximum values for the unpaired interval
plot(x, mean_max_unpaired_values, '-o', 'Color', [0.2, 0.8, 0.2], 'LineWidth', 2);

if retrieval==0
% Plot the mean maximum values for the new interval
plot(1:15, mean_end_max_values, '-o', 'Color', [0.2,0.5,0.7], 'LineWidth', 2);

% Create the shaded area for SEM for the shock
fill([x, fliplr(x)], [mean_end_max_values - sem_end_max_values, fliplr(mean_end_max_values + sem_end_max_values)], [0.678, 0.847, 0.902], 'FaceAlpha', 0.3, 'EdgeColor', 'none');
end

% Create the shaded area for SEM for the paired sound 
fill([x, fliplr(x)], [mean_max_values - sem_max_values, fliplr(mean_max_values + sem_max_values)], [0.9294, 0.6902, 0.7882],'EdgeColor','none','FaceAlpha',0.3);

% Create the shaded area for SEM for the unpaired interval
fill([x, fliplr(x)], [mean_max_unpaired_values - sem_max_unpaired_values, fliplr(mean_max_unpaired_values + sem_max_unpaired_values)], [0.7529, 0.9294, 0.8078],'EdgeColor','none','FaceAlpha',0.3);

% Add labels and title
xlabel('Trial Number');
ylabel('DeltaF/F [%]');
title('Mean Maximum DF/F');
set(gca, 'XTick', 1:15); % set x-axis ticks to 1 through 15

% Add legend for shaded areas and red line separately
if retrieval==1
legend({'Paired Sound', 'Unpaired Sound'}, 'Location', 'best');
else
    legend({'Paired Sound', 'Unpaired Sound','Shock'}, 'Location', 'best');
end
hold off;
%% 
 saveas(gcf,strcat(filename,'_photometryAnalysis_total'),'png');
    