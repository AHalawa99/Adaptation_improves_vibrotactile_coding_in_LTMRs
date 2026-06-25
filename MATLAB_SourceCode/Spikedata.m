classdef Spikedata
    %A class designed to hold SpikeTime data, some basic features or
    %descriptors of the data, and some basic manipulations/visualizations
    %in the form of methods. 

    properties
        Name %String name of this Neuron
        Cluster %String name of the neurons cluster 
        Type %SA or RA
        Frequencies %1D list of frequencies
        Amplitudes %1D list of amplitudes
        HasDuplicates %Logical Boolean: Duplicate Freq presentations or no
        SpikeLatency %In seconds
    end
    properties (Constant, Access = private) 
    %Adaptation definiton (pre in seconds, and cutoff in %)
    %Also settings for FR plot kernels.
        cutoff = 5;
        deltat = 0.5;
        slide = 0.1;
        kernel = 'G';
        pre = 1;
    end
    properties (Access = public)
        Triggers %2D array of Trigger times, fxa
        Timestamps %rows are spiketimes entire session, amp is column
        MainData %3D cell of spiketimes. Rows and columns are fxa
                 %third dimension is seconds. so 32 z-stacks. 
                 % This is because I like to catch the 2 seconds
                 % after a stimulus. Each cell stores a list of 
                 % spiketimes during that second
    end



    methods (Access = public)

        %New Function: Non-integer second splicer
        function [spiketimes,spiketrain] = getspikes2_indices(obj,f,a,interval,startatzero)
            allspikes = obj.getspikes_indices(f,a);
            mask = ((allspikes>=interval(1))&(allspikes<=interval(2)));
            spiketimes = allspikes(mask);

            if startatzero
                spiketimes = spiketimes - interval(1);
                n = (interval(2) - interval(1)) * 10000;
                tbins = (1:n)*(1/10000);
                spiketrain = hist(spiketimes,tbins)';
            else
                spiketrain = [];
            end
        end

        %Total number of spikes for that f/a combination using indices
        function n = totalspikesindx(obj,f,a)
            trigger = obj.Triggers(f,a); stimend = trigger + 32;
            spiketimes = obj.Timestamps(:, a);
            Mask = (trigger <= spiketimes) & (spiketimes <= stimend);
            n = sum(Mask);
        end

        %Spike times (1D array) for that trial (f/a combo) using indices
        function spiketimes = getspikes_indices(obj,f,a)
            spikecell = obj.MainData(f,a,1:30); spiketimes = [];
            for i = 1:30
                spiketimes = cat(1, spiketimes, spikecell{i});
            end
        end

        %Get the Spikecell
        function spikecell = getspikecell(obj)
            F = length(obj.Frequencies);
            A = length(obj.Amplitudes);
            spikecell = cell(F,A);
            for f = 1:F
                for a = 1:A
                    cell_temp = obj.MainData(f,a,1:30);
                    for s = 1:30
                        spikecell{f,a} = cat(1,spikecell{f,a},cell_temp{s});
                    end
                end
            end
        end

        %Total number of spikes during that f/a combo, on second s
        %of stimulus presentation. Use indices as inputs
        %s must be in 1:1:32. s must be integer
        function n = totalspikesthatsecondindx(obj,f,a,s)
            n = length(obj.MainData{f,a,s});
        end

        %Spike times (1D array) for that trial (f/a), that second, using
        %indices!
        function spiketimes = getspikesthatsecondindx(obj,f,a,s)
            spiketimes = obj.MainData{f,a,s}; 
        end


        %Return the Index of this Frequency and Amplitude combo
        %returns index. Input are in Hz and V. Opposite of above

        %If trial does not exist (Trigger NaN), then error!
        function [f,a] = getindices(obj, Hz, V)
            if (~ismember(Hz, obj.Frequencies))
                error('No stimulus of this frequency was used!')
            elseif (~ismember(V, obj.Amplitudes))
                error('No stimulus of this amplitude was used!')
            end

            if (obj.HasDuplicates) && (Hz == 2)
                f = input('There are five presentations of this stimulus frequency at this amplitude , please specificy which you want! (1-5)');
                if (f <= 0) || (5 < f)
                    error('I said five presentations you idiot! Try again')
                end
            elseif (obj.HasDuplicates) && (Hz == 5)
                temporary = input('There are two presentations of this stimulus frequency at this amplitude, please specificy which you want! (1-2)');
                f = 5 + temporary;
                if (f <= 5) || (7 < f)
                    error('I said two presentations you idiot! Try again')
                end
            else
                f = 1;
                while (obj.Frequencies(f) ~= Hz)
                    f = f+1;
                end
            end
            a = 1;
            while (obj.Amplitudes(a) ~= V)
                a = a+1;
            end
            if isnan(obj.Triggers(f,a))
                error('This trial was never done!')
            end
        end

        %Make Entrainment Matrix for that voltge
        %frequency x 32, where each column is one second 
        %temporary has duplicates. entrainmentmatrixND does not
        function [EntrainmentMatrixND, Temporary] = getentrainmentdata(obj, V)
            Temporary = zeros(length(obj.Frequencies), 32);
            EntrainmentMatrixND = zeros(length(unique(obj.Frequencies)),32);
 
            for f = 1:length(obj.Frequencies)
                try
                    [ff,a] = obj.getindices(obj.Frequencies(f), V);
                    assert(ff==f)
                    for s = 1:32
                        n_spikes = obj.totalspikesthatsecondindx(f,a,s);
                        n_expected = obj.Frequencies(f);
                        entrainment = n_spikes/n_expected * 100;
                        Temporary(f,s) = entrainment;
                    end
                catch
                    Temporary(f,:) = NaN;
                end
            end
            if obj.HasDuplicates
                EntrainmentMatrixND(1,:) = mean(Temporary(1:5,:),1);
                EntrainmentMatrixND(2,:) = mean(Temporary(6:7,:),1);
                EntrainmentMatrixND(3:length(unique(obj.Frequencies)),:) = Temporary(8:length(obj.Frequencies),:);
            else
                EntrainmentMatrixND = Temporary;
            end
        end

        %Plot the FR Histogram for that trial(f/a) using indices, deltaT.
        function plot_indices(obj,f,a, deltaT)
            spiketimes = obj.getspikes_indices(f,a); numbins = 32/deltaT;
            r = zeros(1, numbins); Hz = obj.Frequencies(f);
            for t = 1:numbins
                Mask = (deltaT*(t-1) <= spiketimes) & (spiketimes <= deltaT*t);
                r(t) = sum(Mask)/deltaT;
            end
            bar(r)
            delete(findall(gcf,'type','annotation'))
            msg = append('Bins (', num2str(deltaT*1000), 'ms)');
            xlabel(msg); ylabel('Firing Rate (Hz)');
            mstr = append(num2str(Hz),'Hz');
            title(mstr);
        end

        %Get the filtered firing rate vector. For kernel plots
        function [r,msg] = getkernelFr(obj,Hz,V,deltaT,slide,kernel)
            if nargin == 3
                deltaT = obj.deltat; slide = obj.slide; kernel = obj.kernel;
            end
            spiketimes = obj.getspikes(Hz,V);
            if ~ismember(kernel,['SW','G','A'])
                error('Kernel not supported. Please use either SW, G, or A')
            elseif strcmp(kernel,'SW')
                r = Slidingwindow(spiketimes,deltaT,slide);
                msg = 'Kernel: Sliding Window';
            elseif strcmp(kernel,'G')
                r = Gaussian(spiketimes,deltaT,slide);
                msg = 'Kernel: Gaussian';
            elseif strcmp(kernel,'A')
                r = Alpha(spiketimes,deltaT, slide);
                msg = 'Kernel: Half-Rectifying Alpha';
            end
            msg = append(msg, ', DeltaT = ',num2str(deltaT),'    ');
        end

        %Get the filtered firing rate vector. For kernel plots. Using
        %Indices
        function [r,msg] = getkernelFr_indx(obj,f,a,deltaT,slide,kernel)
            if nargin == 3
                deltaT = obj.deltat; slide = obj.slide; kernel = obj.kernel;            
            end
            spiketimes = obj.getspikes_indices(f,a);
            if ~ismember(kernel,['SW','G','A'])
                error('Kernel not supported. Please use either SW, G, or A')
            elseif strcmp(kernel,'SW')
                r = Slidingwindow(spiketimes,deltaT,slide);
                msg = 'Kernel: Sliding Window';
            elseif strcmp(kernel,'G')
                r = Gaussian(spiketimes,deltaT,slide);
                msg = 'Kernel: Gaussian';
            elseif strcmp(kernel,'A')
                r = Alpha(spiketimes,deltaT, slide);
                msg = 'Kernel: Half-Rectifying Alpha';
            end
            msg = append(msg, ', DeltaT = ',num2str(deltaT),'    ');

        end

        %Extract Duplicates Firing Rates.
        %Twoes are 5 x 32 x a arrays
        %fives are 2 x 32 x a arrays
        %each value is the firing rate on that second 
        function [twoes,fives] = getduplicates(obj)
            if ~obj.HasDuplicates
                error('This Neuron has no duplicates to extract!')
            end
            twoes = zeros(5,32,length(obj.Amplitudes));
            fives = zeros(2,32,length(obj.Amplitudes));
            for a = 1:length(obj.Amplitudes)
                for s = 1:32
                    for i = 1:7
                        if ismember(i,1:5)
                            twoes(i,s,a) = length(obj.getspikesthatsecondindx(i,a,s));
                        elseif ismember(i,6:7)
                            fives(i-5,s,a) = length(obj.getspikesthatsecondindx(i,a,s));
                        else
                            error('Something went wrong')
                        end
                    end
                end
            end
        end
       

    end



    methods
        % Construct an instance of this class       
        function obj = Spikedata(filename) %must be a master
            df = readtable(filename, 'FileType', 'spreadsheet', 'Sheet', 'Timestamps');
            obj.Timestamps = table2array(df);
            df = readtable(filename, 'FileType', 'spreadsheet', 'Sheet', 'Frequencies');
            obj.Frequencies = table2array(df);
            u_f = unique(obj.Frequencies);
            obj.HasDuplicates = ~(length(obj.Frequencies) == length(u_f));
            df = readtable(filename, 'FileType', 'spreadsheet', 'Sheet', 'Triggers');
            obj.Triggers = table2array(df);
            df = readtable(filename, 'FileType', 'spreadsheet', 'Sheet', 'Amplitudes');
            obj.Amplitudes = table2array(df);
            df = readtable(filename, 'FileType','spreadsheet','Sheet', 'Info');
            obj.Name = df{1,1};
            obj.Type = df{1,2};
            obj.SpikeLatency = df{1,3};
            type = obj.Type{1};
            if type(1) ~= 'S'
                obj.Cluster = df{1,4};
            else
                obj.Cluster = {'SA'};
            end

            obj.MainData = cell(length(obj.Frequencies), length(obj.Amplitudes), 32);
            for f = 1:length(obj.Frequencies)
                for a = 1:length(obj.Amplitudes)
                    spiketimes = obj.Timestamps(:, a);
                    trigger = obj.Triggers(f,a) + obj.SpikeLatency - 0.001; 
                    stimend = trigger + 32;
                    seconds = trigger:1:stimend;
                    if isnan(trigger)
                        for s = 1:32
                            obj.MainData{f,a,s} = [];
                        end
                    else
                        for s = 1:32
                            tt = seconds(s); 
                            Mask = (tt <= spiketimes) & (spiketimes <= tt+1);
                            maskedspiketimes = spiketimes(Mask);
                            obj.MainData{f,a,s} = maskedspiketimes - trigger;
                        end
                    end
                end
            end

            % if obj.Type{1} == 'RA' %#ok<BDSCA> 
            %     obj.pre = 1;
            % elseif obj.Type{1} == 'SA' %#ok<BDSCA> 
            %     obj.pre = 1;
            % end

            %Remove all the trials where total spikes were less than 5
            for f = 1:length(obj.Frequencies)
                for a = 1:length(obj.Amplitudes)
                    if obj.totalspikesindx(f,a) < 5
                        for s = 1:30
                            obj.MainData{f,a,s} = [];
                        end
                    end
                end
            end

        end
        
        %Get the adaptation and kernel settings printed
        function settings = settings(obj)
            settings = [obj.pre,obj.cutoff,obj.deltat,obj.slide,str2double(obj.kernel)];
            msg = append('Pre:',num2str(obj.pre),newline,'Cutoff:',num2str(obj.cutoff),newline,'DeltaT:',num2str(obj.deltat),newline,'Kernel:',num2str(obj.kernel));
            fprintf(msg)
        end

        %Total number of spikes for that Hz/V combo, using actual values
        function n = totalspikes(obj, Hz, V)
            [f,a] = obj.getindices(Hz,V);
            n = obj.totalspikesindx(f,a);
        end


        %Total number of spikes during Hz/V combo, on second s of stimulus.
        %Uses actual values, not indices. 
        function n = totalspikesthatsecond(obj,Hz,V,s)
            [f,a] = obj.getindices(Hz,V);
            n = obj.totalspikesthatsecondindx(f,a,s);
        end


        %Spike times (1D array) for that trial (Hz/V), that second
        function spiketimes = getspikesthatsecond(obj,Hz,V,s)
            [f,a] = obj.getindices(Hz,V);
            spiketimes = obj.MainData{f,a,s};
        end
        

        %Spike times (1D array) for that trial (Hz/V combo)
        function spiketimes = getspikes(obj,Hz,V)
            [f,a] = obj.getindices(Hz,V);
            spikecell = obj.MainData(f,a,1:30); spiketimes = [];
            for i = 1:30
                spiketimes = cat(1, spiketimes, spikecell{i});
            end 
        end


        %Firing Rate (1D array) for that trial (Hz/V) in bins of size
        %deltaT.
        function r = getFR(obj,Hz,V,deltaT)
            spiketimes = obj.getspikes(Hz,V); numbins = 32/deltaT;
            r = zeros(1, 32/deltaT);
            for t = 1:numbins
                Mask = (deltaT*(t-1) <= spiketimes) & (spiketimes <= deltaT*t);
                r(t) = sum(Mask)/deltaT;
            end
        end


        %Get Firing Rate for that trial (Hz/V) that second. DeltaT = 1s
        function r = getFRthatsecond(obj,Hz,V,s)
            temporary = obj.getFR(Hz,V,1);
            r = temporary(s);
        end

%        Get the spikes times for fitting the GLM
        function [GLMdata,GLMspikes] = getGLMspikes(obj)
            
            GLMdata = cell(length(obj.Frequencies), length(obj.Amplitudes), 30);

            for f = 1:length(obj.Frequencies)
                for a = 1:length(obj.Amplitudes)
                    spiketimes = obj.Timestamps(:, a);
                    trigger = obj.Triggers(f,a);
                    stimstart = trigger + obj.SpikeLatency - 0.001; 
                    stimend = stimstart + 30;
                    seconds = stimstart:1:stimend;
                    if isnan(trigger)
                        for s = 1:30
                            GLMdata{f,a,s} = [];
                        end
                    else
                        for s = 1:30
                            tt = seconds(s); 
                            Mask = (tt <= spiketimes) & (spiketimes <= tt+1);
                            maskedspiketimes = spiketimes(Mask);
                            GLMdata{f,a,s} = maskedspiketimes - stimstart;
                        end
                    end
                end
            end
            
            GLMspikes = [];
            accumilator = 0;
            for a = 1:length(obj.Amplitudes)
                for f = 1:length(obj.Frequencies)
                    spikecell = GLMdata(f,a,:); spiketimes = [];
                    for z = 1:30
                        spiketimes = cat(1,spiketimes,spikecell{z});
                    end
                    spiketimes = spiketimes + 30*accumilator;
                    accumilator = accumilator + 1;
                    GLMspikes = cat(1,GLMspikes,spiketimes);
                end
            end

        end

%The old version above takes out only the 30 seconds starting at trigger
%and.
%The new version starts 500ms before trigger and ends 500ms after trigger.
%This is to capture the step size shifts in force output, which will be
%included in the GLM fitting data. 

%GLMdata is a the cell fxax31, where each z stack represents the spikes
%during that second of the stimulus 
%GLMspikes is a spiketrain where the 31 second trains are stitched
%together, and then the spiketimes are trnslated to make sense in this new
%stitched context. See accumilator implementation. 

 function [GLMdata,GLMspikes] = getGLMspikes31(obj)
            
            GLMdata = cell(length(obj.Frequencies), length(obj.Amplitudes), 31);

            for f = 1:length(obj.Frequencies)
                for a = 1:length(obj.Amplitudes)
                    spiketimes = obj.Timestamps(:, a);
                    trigger = obj.Triggers(f,a);
                    stimstart = trigger- 0.5 + obj.SpikeLatency - 0.001; %0.001 Aur Delay
                    stimend = stimstart + 30.5;
                    seconds = stimstart:1:stimend;
                    if isnan(trigger)
                        for s = 1:31
                            GLMdata{f,a,s} = [];
                        end
                    else
                        for s = 1:31
                            tt = seconds(s); 
                            Mask = (tt <= spiketimes) & (spiketimes <= tt+1);
                            maskedspiketimes = spiketimes(Mask);
                            GLMdata{f,a,s} = maskedspiketimes - stimstart;
                        end
                    end
                end
            end
            
            GLMspikes = [];
            accumilator = 0;
            for a = 1:length(obj.Amplitudes)
                for f = 1:length(obj.Frequencies)
                    spikecell = GLMdata(f,a,:); spiketimes = [];
                    for z = 1:31
                        spiketimes = cat(1,spiketimes,spikecell{z});
                    end
                    spiketimes = spiketimes + 31*accumilator;
                    accumilator = accumilator + 1;
                    GLMspikes = cat(1,GLMspikes,spiketimes);
                end
            end

        end

%         %Get the spikes for fitting the GLM
%         %Second version of this function which is designed to work on the
%         %first 1 secon chunk of each stimulus. The previous version was for
%         %the entire 30sec stimulus
%         %We are still using the 500ms pre stimulus aurora stimulus from the
%         %file, so extract those spikes 500ms before the trigger. 
%         %Many neurons fire to this step increase. More data. 
%         function GLMspikes = getGLMspikes2(obj)
%             
%             GLMdata = cell(length(obj.Frequencies), length(obj.Amplitudes), 2);
% 
%             for f = 1:length(obj.Frequencies)
%                 for a = 1:length(obj.Amplitudes)
%                     spiketimes = obj.Timestamps(:, a);
%                     trigger = obj.Triggers(f,a);
%                     stimstart = trigger - 0.5; stimend = trigger + 1;
%                     if isnan(trigger)
%                         for s = 1:2
%                             GLMdata{f,a,s} = [];
%                         end
%                     else %This is done different because it specifically for the special 1.5sec only
%                         %Had to write around the integer based cell design
%                         Mask1 = (stimstart <= spiketimes) & (spiketimes <= stimstart+1);
%                         maskedspiketimes = spiketimes(Mask1);
%                         GLMdata{f,a,1} = maskedspiketimes - trigger + 0.5 ;
%                         Mask2 = (stimstart+1 <= spiketimes) & (spiketimes <= stimend);
%                         maskedspiketimes2 = spiketimes(Mask2);
%                         GLMdata{f,a,2} = maskedspiketimes2 - trigger + 0.5 ;
%                     end
%                 end
%             end
%             
%             GLMspikes = [];
%             accumilator = 0;
%             for a = 1:length(obj.Amplitudes)
%                 for f = 1:length(obj.Frequencies)
%                     spikecell = GLMdata(f,a,:); spiketimes = [];
%                     for z = 1:2
%                         spiketimes = cat(1,spiketimes,spikecell{z});
%                     end
%                     spiketimes = spiketimes + 0.001 - obj.SpikeLatency;
%                     spiketimes = spiketimes + 1.5*accumilator;
%                     accumilator = accumilator + 1;
%                     GLMspikes = cat(1,GLMspikes,spiketimes);
%                 end
%             end
% 
%         end


        %Plot the FR Histogram for that trial(Hz/V), deltaT.
        function plot(obj, Hz,V, deltaT)
            if nargin == 3
                deltaT = obj.deltat;
            end
            r = obj.getFR(Hz,V,deltaT);
            figure; bar(r)
            delete(findall(gcf,'type','annotation'))
            msg = append('Bins (', num2str(deltaT*1000), 'ms)');
            xlabel(msg); ylabel('Firing Rate (Hz)');
            mstr = append('Rate Histogram - ',num2str(Hz),'Hz / ',num2str(V),'V');
            title(mstr, 'FontSize', 12);
        end

        %Plot the FR with a kernel. Choose between SW, G, or A
        %These are sliding window, gaussian, or alpha
        %input both deltaT and the slide factor.
        function plotfiltered(obj,Hz,V,deltaT,slide,kernel)
            if nargin == 3
                deltaT = obj.deltat; slide = obj.slide; kernel = obj.kernel;            
            end
            figure;
            [r,msg] = obj.getkernelFr(Hz,V,deltaT,slide,kernel);
            slides = 0:slide:32;
            plot(slides,r)
            delete(findall(gcf,'type','annotation'))
            xlim([0,32])
            xlabel('Time(s)'); ylabel('Firing Rate (Hz)');
            mstr = append(obj.Name,' Rate Plot - ',num2str(Hz),'Hz / ',num2str(V),'V');
            title(mstr, 'FontSize', 12); subtitle(msg)
            %annotation('textbox', [0.6, 0.8, 0.1, 0.1], 'String', msg);
            y_lim = get(gca, 'YLim');
            Y2 = 0:10:y_lim(2);
            X2 = 30*ones(1,length(Y2)); hold on
            plot(X2,Y2,'--k','LineWidth',0.5); hold off
        end

        %FR plot for speciic frequency
        %Diff color lines are different amplitues
        function plotfreq(obj,Hz,deltaT,slide,kernel)
            if nargin == 2
                deltaT = obj.deltat; slide = obj.slide; kernel = obj.kernel;            
            end
            [f,~] = obj.getindices(Hz,2.5);
            figure; delete(findall(gcf,'type','annotation'))
            slides = 0:slide:32; hold on
            r = zeros(length(obj.Amplitudes),length(slides));
            r_stats = zeros(4, length(slides)); %first row is mean, second is S.E.M, third is mean + sem, fourth is mean - sem.
            for a = 1:length(obj.Amplitudes)
                [r(a,:),msg] = obj.getkernelFr_indx(f,a,deltaT,slide,kernel);
            end
            subplot(1,5,1:3); 
            plot(slides,r()); xlim([0, 32])
            xlabel('Time(s)'); ylabel('Firing Rate (Hz)');
            y_lim2 = get(gca, 'YLim');
            Y2 = 0:10:y_lim2(2);
            X2 = 30*ones(1,length(Y2)); hold on
            plot(X2,Y2,'--k','LineWidth',0.5)
            legend_str = cellstr(num2str(obj.Amplitudes));
            for i = 1:length(legend_str)
                legend_str{i} = append(legend_str{i},'V');
            end
            legend(legend_str, 'Location', 'northeastoutside')
            y_lim = get(gca, 'YLim');
            subtitle(msg, FontSize=9)

            r_stats(1,:) = mean(r,1); sd = std(r,0,1);
            r_stats(2,:) = sd ./  sqrt(length(obj.Amplitudes));
            r_stats(3,:) = r_stats(1,:) + r_stats(2,:);
            r_stats(4,:) = r_stats(1,:) - r_stats(2,:);

            subplot(1,5,4:5)
            plot(slides,r_stats(3,:),'LineStyle', 'none');hold on
            plot(slides,r_stats(4,:),'LineStyle', 'none');hold on
            x2 = [slides, fliplr(slides)];
            inBetween = [r_stats(4,:), fliplr(r_stats(3,:))];
            fill(x2, inBetween, [0.8275,0.8275,0.8275]);
            plot(slides,r_stats(1,:),'LineWidth',2,'Color', 'k'); hold on
            xlabel('Time(s)'); ylabel('Firing Rate (Hz)'); xlim([0, 32]);
            msg = [msg, newline, 'Mean +/- 1 S.E.M'];
            ylim(y_lim);
            Y2 = 0:10:y_lim(2);
            X2 = 30*ones(1,length(Y2));
            plot(X2,Y2,'--k','LineWidth',0.5)
            sgtitle(append(obj.Name, ' - ',num2str(Hz),'Hz'))
            subtitle(msg, FontSize=9)
            
        end
  
        

        %Plot the whole session using histogram bins.
        function plotsession(obj,V,deltaT)
            if nargin == 2
                deltaT = obj.deltat;
            end
            figure; [~,a] = obj.getindices(100,V);
            for f = 1:length(obj.Frequencies)
                subplot(2,ceil(length(obj.Frequencies)/2), f)
                obj.plot_indices(f,a,deltaT)
            end
            mstr = append(num2str(V),'V Stimulus Presentations');
            sgtitle(mstr);
        end

        %Plot all the sessions, each figure is a diff V
        function plotsessions(obj)
            for i = 1:length(obj.Amplitudes)
                V = obj.Amplitudes(i);
                obj.plotsession(V)
            end
        end


        %BinaryAdaptationMatrix: fxa binary matrix. Adapted trials = 1.
        function matrix = binaryadapt(obj,pre,cutoff)
            if nargin == 1
                pre = obj.pre; cutoff = obj.cutoff;
            end
            matrix = zeros(length(obj.Frequencies), length(obj.Amplitudes));
            for f = 1:length(obj.Frequencies)
                for a = 1:length(obj.Amplitudes)
                    post = obj.getpost(f,a,pre);
                    r0 = 0; r1 = 0;
                    for i = 1:pre
                        second = i;
                        r0 = r0 + obj.totalspikesthatsecondindx(f,a,second);
                    end
                    for i = 1:post
                        second = 31 - i;
                        r1 = r1 + obj.totalspikesthatsecondindx(f,a,second);
                    end
                    r0 = r0/pre; r1 = r1/post;
                    diff = ((r0-r1)/r0)*100;
                    if isnan(diff) || isinf(diff)
                        matrix(f,a) = NaN;
                    elseif diff > cutoff
                        matrix(f,a) = 1;
                    end
                end
            end
%             if obj.HasDuplicates
%                 if matrix(1:7,:) == ones(7,length(obj.Amplitudes))
%                     new_matrix = zeros(length(unique(obj.Frequencies)),length(obj.Amplitudes));
%                     new_matrix(1:2,:) = ones(2, length(obj.Amplitudes));
%                     new_matrix(3:length(unique(obj.Frequencies)),:) = matrix(8:length(obj.Frequencies),:);
%                     matrix = new_matrix;
%                 else
%                     error('Cannot Average Duplicates Together')
%                 end
%            end
        end

        %Non-AdaptationMatrix: fxa matrix with scores regarding degree to 
        % which the neuron DOES NOT adapt to the matrix
        function matrix = nonadaptmatrix(obj,pre)
            if nargin == 1
                pre = obj.pre;
            end
            matrix = zeros(length(obj.Frequencies), length(obj.Amplitudes));
            for f = 1:length(obj.Frequencies)
                for a = 1:length(obj.Amplitudes)
                    post = obj.getpost(f,a,pre);
                    r0 = 0; r1 = 0;
                    for i = 1:pre
                        second = i;
                        r0 = r0 + obj.totalspikesthatsecondindx(f,a,second);
                    end
                    for i = 1:post
                        second = 31 - i;
                        r1 = r1 + obj.totalspikesthatsecondindx(f,a,second);
                    end
                    r0 = r0/pre; r1 = r1/post;
                    unadapted_score = (r1/r0) * 100;

                    if isinf(unadapted_score)
                        unadapted_score = NaN;
                    end

                    if unadapted_score > 100
                        unadapted_score = 100;
                    end
                    matrix(f,a) = unadapted_score;
                end
            end
        end


        %Non-Adaptation Matrix but with duplicate frequencies averaged
        function matrix = invadaptmatrixND(obj,pre)
            if nargin == 1
                pre = obj.pre;
            end
            temp1 = obj.nonadaptmatrix(pre);
            if ~obj.HasDuplicates
                matrix = temp1;
            else
                matrix = zeros(length(unique(obj.Frequencies)),length(obj.Amplitudes));
                temp2 = temp1(1:5,:); temp2 = mean(temp2,1);
                temp3 = temp1(6:7,:); temp3 = mean(temp3,1);
                matrix(1:2,:) = [temp2; temp3];
                matrix(3:length(unique(obj.Frequencies)),:) = temp1(8:length(obj.Frequencies),:);
            end
        end

        %Score 2 Matrix: Non-Adaptation Matrix with values normalized to be
        %out of 50
        %Then values are added with (punish for not being in 100%
        %entrainment) score whihc are also normalized to be out of 50

        %Duplicates are averaged i.e this is an unique(f) x a matrix
        function [scores2_matrix, matrix2] = score2_helper(obj,pre)
            if nargin == 1
                pre = obj.pre;
            end

            matrix1 = obj.invadaptmatrixND(pre);

            matrix2 = zeros(length(unique(obj.Frequencies)), length(obj.Amplitudes));

            for a = 1:length(obj.Amplitudes)
                V = obj.Amplitudes(a);
                ent = obj.getentrainmentdata(V);
                ent = ent(:,1); %Old algorithm: mean(ent(:,1:30),2);

                matrix2(:,a) = ent/100;
            end

            matrix2 = score_part2(matrix2);
            
            scores2_matrix = (matrix1./2 + 50) - matrix2./2;
            %scores2_matrix = matrix1 - matrix2;
        end

        %Score 2
        function score2 = score2(obj,pre)
            if nargin == 1
                pre = obj.pre;
            end
            score2matrix = obj.score2_helper(pre);
            score2 = mean(score2matrix,2);
        end


        %Score Vector: Non-adaptation vector (freq), 
        % averaging the amplitudes, and duplicate freq together. 
        function averaged_matrix = score(obj,pre)
            if nargin == 1
                pre = obj.pre;
            end
            matrix = obj.invadaptmatrixND(pre);
            averaged_matrix = mean(matrix,2);

        end

        %Heatmap (score 1) with all amplitudes
        function heatmapraw1(obj,pre)
            if nargin == 1
                pre = obj.pre;
            end
            figure;
            heatmap(obj.Amplitudes,unique(obj.Frequencies), obj.invadaptmatrixND(pre), 'Colormap', cool, 'CellLabelColor', 'auto', 'ColorLimits',[0 100]);
            colorbar; grid off;
            delete(findall(gcf,'type','annotation'))
            ylabel('Frequencies (Hz)'); xlabel('Amplitudes (V)')
            title(append(obj.Name,' Stimulus Preference (1)'));
        end

        %Heatmap (score 2) with all amplitudes
        function heatmapraw2(obj,pre)
            if nargin == 1
                pre = obj.pre;
            end
            figure;
            heatmap(obj.Amplitudes,unique(obj.Frequencies), obj.score2_helper(pre), 'Colormap', cool, 'CellLabelColor', 'auto', 'ColorLimits',[0 100]);
            colorbar; grid off;
            delete(findall(gcf,'type','annotation'))
            ylabel('Frequencies (Hz)'); xlabel('Amplitudes (V)')
            title(append(obj.Name,' Stimulus Preference (2)'));
        end

        %Heatmap representation of the score
        function heatmap1(obj,pre)
            if nargin == 1
                pre = obj.pre;
            end
            figure;
            heatmap('Score',unique(obj.Frequencies), obj.score(pre), 'Colormap', cool, 'CellLabelColor', 'auto', 'ColorLimits',[0 100]);
            colorbar; grid off;
            delete(findall(gcf,'type','annotation'))
            ylabel('Frequencies (Hz)')
            title(append(obj.Name,' Frequency Preference (1)'));
        end

        %Heatmap representation of the score
        function heatmap2(obj,pre)
            if nargin == 1
                pre = obj.pre;
            end
            figure;
            heatmap('Score',unique(obj.Frequencies), obj.score2(pre), 'Colormap', cool, 'CellLabelColor', 'auto', 'ColorLimits',[0 100]);
            colorbar; grid off;
            delete(findall(gcf,'type','annotation'))
            ylabel('Frequencies (Hz)')
            title(append(obj.Name,' Frequency Preference (2)'));
        end

        %MasterFR for that voltage (V). NO AVERAGING. No duplicates
        function plotmasterfr_amp(obj,V, deltaT, slide, kernel)
            if nargin == 2
                deltaT = obj.deltat; slide = obj.slide; kernel = obj.kernel;
            end
            [~,a] = obj.getindices(100,V); slides = 0:slide:32;
            r_temp = zeros(length(obj.Frequencies), length(slides));
            for f = 1:length(obj.Frequencies)
                r_temp(f,:) = obj.getkernelFr_indx(f,a,deltaT,slide,kernel);
            end
            
            r = zeros(length(unique(obj.Frequencies)), length(slides));
            if obj.HasDuplicates
                r(1,:) = mean(r_temp(1:5,:),1);
                r(2,:) = mean(r_temp(6:7,:),1);
                r(3:length(unique(obj.Frequencies)),:) = r_temp(8:length(obj.Frequencies),:);
                fprintf('This has duplicates that were averaged together!')
            else
                r = r_temp;
            end
    
            figure; cmap = jet(length(unique(obj.Frequencies))); hold on
            for i = 1:size(r,1)
            plot(slides,r(i,:), 'Color', cmap(i,:)); hold on
            end
            y_lim = get(gca, 'YLim');
            Y2 = 0:10:y_lim(2);
            X2 = 30*ones(1,length(Y2)); hold on
            plot(X2,Y2,'--k','LineWidth',0.5);
            legend_str = cellstr(num2str(unique(obj.Frequencies)));
            for i = 1:length(legend_str)
                legend_str{i} = append(legend_str{i},'Hz');
            end
            legend(legend_str, 'Location', 'eastoutside')
            msg = append(obj.Name,' Master FR Plot - ',num2str(V),'V');
            title(msg, 'FontSize', 12);
            ylabel('FR (Hz)')
            xlabel('Time (s)')
        end

        %Master FR for ALL voltages averaged together. No duplicates
        function r = plotmasterfr(obj,deltaT,slide,kernel)
            if nargin == 1
                deltaT = obj.deltat; slide = obj.slide; kernel = obj.kernel;
            end
            slides = 0:slide:32;
            r_temp = zeros(length(obj.Frequencies), length(slides), length(obj.Amplitudes));
            r_tempND = zeros(length(unique(obj.Frequencies)),length(slides),length(obj.Amplitudes));
            for a = 1:length(obj.Amplitudes)
                for f = 1:length(obj.Frequencies)
                    r_temp(f,:,a) = obj.getkernelFr_indx(f,a,deltaT,slide,kernel);
                end
            end
            if obj.HasDuplicates
                r_tempND(1,:,:) = mean(r_temp(1:5,:,:),1);
                r_tempND(2,:,:) = mean(r_temp(6:7,:,:),1);
                r_tempND(3:length(unique(obj.Frequencies)),:,:) = r_temp(8:length(obj.Frequencies),:,:);
                fprintf('This has duplicates that were averaged together!')
            else
                r_tempND = r_temp;
            end
            r = mean(r_tempND,3);

            figure; cmap = jet(length(unique(obj.Frequencies))); hold on
            for i = 1:size(r,1)
            plot(slides,r(i,:), 'Color', cmap(i,:)); hold on
            end
            y_lim = get(gca, 'YLim');
            Y2 = 0:10:y_lim(2);
            X2 = 30*ones(1,length(Y2)); hold on
            plot(X2,Y2,'--k','LineWidth',0.5);
            legend_str = cellstr(num2str(unique(obj.Frequencies)));
            for i = 1:length(legend_str)
                legend_str{i} = append(legend_str{i},'Hz');
            end
            legend(legend_str, 'Location', 'eastoutside')
            msg = append(obj.Name,' Master FR Plot - All Voltages Averaged');
            title(msg, 'FontSize', 12);
            hold off
        end

        %Plot Entrainment vs Time for this specific Voltage
        %Different lines/colors are different frequencies
        %Duplicates are averaged. Only first 30sec included
        function plotentrainment(obj,V, ytrue)
            if nargin == 2
                ytrue = false;
            end

            entrainmentmatrix = obj.getentrainmentdata(V); %14f x 32s Matrix. Only use 30s for plot
            cmap = jet(length(unique(obj.Frequencies)));
            
            figure; delete(findall(gcf,'type','annotation'))
            for f = 1:length(unique(obj.Frequencies))
            plot(1:30,entrainmentmatrix(f,1:30),"Color",cmap(f,:)); hold on
            end
            xlim([0 30]); ylabel('% Entrainment'); xlabel('Time (s)');
            title(append(obj.Name, ' ',num2str(V),'V Stimulus'), 'FontSize',12)

            legend_str = cellstr(num2str(unique(obj.Frequencies)));
            for i = 1:length(legend_str)
                legend_str{i} = append(legend_str{i},'Hz');
            end
            legend(legend_str,'Location','eastoutside')
            brighten(-1)
            hold off
            if obj.HasDuplicates
                fprintf('This has duplicates that were averaged together!')
            end
            if ytrue
                ylim([0 150])
            end
        end

        %Plot Entrainment vs Time for all voltages averaged
        %Different lines/colors are different frequencies
        %Duplicates are averaged. Only first 30sec included
        function plotmaster_entrain(obj, ymax_hundredd)
            if nargin == 1
                ymax_hundredd = false;
            end
            entrainmentarray = zeros(length(unique(obj.Frequencies)),32,length(obj.Amplitudes));
            for a = 1:length(obj.Amplitudes)
                entrainmentarray(:,:,a) = obj.getentrainmentdata(obj.Amplitudes(a));
            end
            entrainmentmatrix = mean(entrainmentarray,3);
            cmap = jet(length(unique(obj.Frequencies)));
            
            figure; delete(findall(gcf,'type','annotation'))
            for f = 1:length(unique(obj.Frequencies))
            plot(1:30,entrainmentmatrix(f,1:30),"Color",cmap(f,:)); hold on
            end
            xlim([0 30]); ylabel('% Entrainment'); xlabel('Time (s)');
            title(append(obj.Name, ' - All Amplitudes Averaged'), 'FontSize',12)

            legend_str = cellstr(num2str(unique(obj.Frequencies)));
            for i = 1:length(legend_str)
                legend_str{i} = append(legend_str{i},'Hz');
            end
            legend(legend_str,'Location','eastoutside')
            brighten(-1)
            hold off
            if obj.HasDuplicates
                fprintf('This has duplicates that were averaged together!')
            end
            if ymax_hundredd
                ylim([0 100])
            end
        end

        %Tuning Curve (default s = obj.pre)
        %yaxis is %entrainment. xaxis is frequency. 
        %Value is the % entrianment on the first s seconds, averaged 
        function TuningMatrix = tuning(obj,ymax,dont_color_adap,s)
            if nargin < 4
                s = obj.pre;
            end
            if nargin < 3
                dont_color_adap = false;
            end
            %see end of method for one more nargin implementation

            TuningMatrix = zeros(length(unique(obj.Frequencies)),length(obj.Amplitudes)); %fxa
            for a = 1:length(obj.Amplitudes)
                EntrainmentMatrix = obj.getentrainmentdata(obj.Amplitudes(a));
                TuningMatrix(:,a) = EntrainmentMatrix(:,s);
                for iiii = 1:length(EntrainmentMatrix(:,s))
                    if isnan(EntrainmentMatrix(iiii,s))
                        TuningMatrix(iiii,a) = NaN;
                    end
                end
            end


            temp_list = unique(obj.Frequencies);
            if temp_list(1)==2
                TuningMatrix(1,:) = [];
                xaxisstuff = temp_list(2:end);
                if temp_list(2)==5
                    TuningMatrix(1,:) = [];
                    xaxisstuff = xaxisstuff(2:end);
                end
            elseif temp_list(1)==5
                TuningMatrix(1,:) = [];
                xaxisstuff = temp_list(2:end);
            else
                xaxisstuff = temp_list;
            end



            %Remove zeros

                % for f = 1:length(unique(obj.Frequencies))
                %     for a = 1:length(obj.Amplitudes)
                %         if TuningMatrix(f,a) == 0
                %             TuningMatrix(f,a) = NaN;
                %         end
                %     end
                % end

            cmap = jet(length(obj.Amplitudes));
            figure; delete(findall(gcf,'type','annotation'));
            TuningMatrix = TuningMatrix'; %transpose - turn it into an axf matrix for plotting
            Binary = obj.binaryadapt(obj.pre,obj.cutoff);
            for a = 1:length(obj.Amplitudes)
                if dont_color_adap
                    plot(xaxisstuff,max(0,TuningMatrix(a,:)),'-o','Color',cmap(a,:),'MarkerSize',8,'LineWidth',1.5,'MarkerFaceAlpha', 0.5,'MarkerEdgeAlpha', 0.7)
                    hold on
                else
                    plot(xaxisstuff,TuningMatrix(a,:),'-','Color',cmap(a,:),'LineWidth',1.5)
                    hold on
                end
            end

            legend_str = cellstr(num2str(obj.Amplitudes(1:end).*50));
            for i = 1:length(legend_str)
                legend_str{i} = append(legend_str{i},' mN');
            end
            legend(legend_str,'Location','northeastoutside','AutoUpdate','off')
            
            if ~dont_color_adap
            for a = 1:length(obj.Amplitudes)
                    freq = unique(obj.Frequencies);
                    adapted_this_amp = zeros(length(unique(obj.Frequencies)));

                    for f = 1:length(unique(obj.Frequencies))
                        if (obj.HasDuplicates) && (f == 1)
                            adapted_this_amp(f) = Binary(f,a);
                        elseif (obj.HasDuplicates)
                            adapted_this_amp(f) = Binary(f+5,a);
                        else
                            adapted_this_amp(f) = Binary(f,a);
                        end

                        if isnan(adapted_this_amp(f))
                            %Do Nothing
                        elseif adapted_this_amp(f)
                            scatter(freq(f),TuningMatrix(a,f),50,[0 0.4470 0.7410],'filled','MarkerFaceAlpha',0.55) %red for adapting
                        else
                            scatter(freq(f),TuningMatrix(a,f),50,[0.6350 0.0780 0.1840],'filled','MarkerFaceAlpha',0.55) %blue for non adapting
                        end
                    end
            end
            end
            
            %X = 0:10:300; Y = 100*ones(1,length(X));
            %plot(X,Y,'--k','LineWidth',2);
            ylabel('% Entrainment'); xlabel('Frequency (Hz)');
            title(append(obj.Name,' Tuning Curve'), 'FontSize',12,'FontWeight','bold')
            if s==1
                subtitle('30th Second of Stimulation')
            else
                subtitle('30th Second of Stimulation')
            end

            %Include seconds and y and in return you will get the plot 
            %with a ylim of 0 to 100
            if nargin > 1
                ylim([0 ymax])
            end
%             if nargin == 1
%                 xlim([0 50])
%             end
            
            if ~dont_color_adap
                subtitle('Blue: Adapted , Red:Non-Adapted','FontSize',10)
            end
        end

        %Tuning Curve 2 (default s = obj.pre)
        %yaxis is Preference Score. xaxis is frequency. 
        %Value is the % entrianment on the first s seconds, averaged 
        function tuning2(obj,ymax,dont_color_adap)
            if nargin < 4
                s = obj.pre;
            end
            if nargin < 3
                dont_color_adap = false;
            end
            %see end of method for one more nargin implementation

            scores2_matrix = obj.score2_helper(s);
            TuningMatrix = scores2_matrix'; %transpose - turn it into an axf matrix for plotting

            cmap = jet(length(obj.Amplitudes));
            figure; delete(findall(gcf,'type','annotation'));
            Binary = obj.binaryadapt(obj.pre,obj.cutoff);
            for a = 1:length(obj.Amplitudes)
                if dont_color_adap
                    plot(unique(obj.Frequencies),TuningMatrix(a,:),'-o','Color',cmap(a,:),'MarkerSize',8,'LineWidth',1.5); 
                    hold on
                else
                    plot(unique(obj.Frequencies),TuningMatrix(a,:),'-','Color',cmap(a,:),'LineWidth',1.5)
                    hold on
                end
            end

            legend_str = cellstr(num2str(obj.Amplitudes));
            for i = 1:length(legend_str)
                legend_str{i} = append(legend_str{i},'V');
            end
            legend(legend_str,'Location','northeastoutside','AutoUpdate','off')
            
            if ~dont_color_adap
            for a = 1:length(obj.Amplitudes)
                    freq = unique(obj.Frequencies);
                    adapted_this_amp = zeros(length(unique(obj.Frequencies)));

                    for f = 1:length(unique(obj.Frequencies))
                        if (obj.HasDuplicates) && (f == 1)
                            adapted_this_amp(f) = Binary(f,a);
                        elseif (obj.HasDuplicates)
                            adapted_this_amp(f) = Binary(f+5,a);
                        else
                            adapted_this_amp(f) = Binary(f,a);
                        end
                        
                        if isnan(adapted_this_amp(f))
                            %Do Nothing
                        elseif adapted_this_amp(f)
                            scatter(freq(f),TuningMatrix(a,f),50,[0 0.4470 0.7410],'filled','MarkerFaceAlpha',0.55) %red for adapting
                        else
                            scatter(freq(f),TuningMatrix(a,f),50,[0.6350 0.0780 0.1840],'filled','MarkerFaceAlpha',0.55) %blue for non adapting
                        end
                    end
            end
            end
            
            %X = 0:10:300; Y = 100*ones(1,length(X));
            %plot(X,Y,'--k','LineWidth',2);
            ylabel('Preference Score'); xlabel('Frequency (Hz)');
            title(append(obj.Name,' Preference Curve'), 'FontSize',12,'FontWeight','bold')

            %Include seconds and y and in return you will get the plot 
            %with a ylim of 0 to 100
            if nargin > 1
                ylim([0 ymax])
            end
%             if nargin == 1
%                 xlim([0 50])
%             end
            
            if ~dont_color_adap
                subtitle('Blue: Adapted , Red:Non-Adapted','FontSize',10)
            end
        end

        %Tuning Curve 3 (default s = obj.pre)
        %yaxis is Score1. xaxis is frequency. 
        %Value is the % entrianment on the first s seconds, averaged 
        function tuning3(obj,ymax,dont_color_adap)
            if nargin < 4
                s = obj.pre;
            end
            if nargin < 3
                dont_color_adap = false;
            end
            %see end of method for one more nargin implementation

            scores1_matrix = obj.invadaptmatrixND(s);
            TuningMatrix = scores1_matrix'; %transpose - turn it into an axf matrix for plotting

            cmap = jet(length(obj.Amplitudes));
            figure; delete(findall(gcf,'type','annotation'));
            Binary = obj.binaryadapt(obj.pre,obj.cutoff);
            for a = 1:length(obj.Amplitudes)
                if dont_color_adap
                    plot(unique(obj.Frequencies),TuningMatrix(a,:),'-o','Color',cmap(a,:),'MarkerSize',8,'LineWidth',1.5); 
                    hold on
                else
                    plot(unique(obj.Frequencies),TuningMatrix(a,:),'-','Color',cmap(a,:),'LineWidth',1.5)
                    hold on
                end
            end

            legend_str = cellstr(num2str(obj.Amplitudes));
            for i = 1:length(legend_str)
                legend_str{i} = append(legend_str{i},'V');
            end
            legend(legend_str,'Location','northeastoutside','AutoUpdate','off')
            
            if ~dont_color_adap
            for a = 1:length(obj.Amplitudes)
                    freq = unique(obj.Frequencies);
                    adapted_this_amp = zeros(length(unique(obj.Frequencies)));

                    for f = 1:length(unique(obj.Frequencies))
                        if (obj.HasDuplicates) && (f == 1)
                            adapted_this_amp(f) = Binary(f,a);
                        elseif (obj.HasDuplicates)
                            adapted_this_amp(f) = Binary(f+5,a);
                        else
                            adapted_this_amp(f) = Binary(f,a);
                        end
                        
                        if isnan(adapted_this_amp(f))
                            %Do Nothing
                        elseif adapted_this_amp(f)
                            scatter(freq(f),TuningMatrix(a,f),50,[0 0.4470 0.7410],'filled','MarkerFaceAlpha',0.55) %red for adapting
                        else
                            scatter(freq(f),TuningMatrix(a,f),50,[0.6350 0.0780 0.1840],'filled','MarkerFaceAlpha',0.55) %blue for non adapting
                        end
                    end
            end
            end
            
            %X = 0:10:300; Y = 100*ones(1,length(X));
            %plot(X,Y,'--k','LineWidth',2);
            ylabel('Non-Adaptation Score'); xlabel('Frequency (Hz)');
            title(append(obj.Name,' Non-Adaptation Curve'), 'FontSize',12,'FontWeight','bold')

            %Include seconds and y and in return you will get the plot 
            %with a ylim of 0 to 100
            if nargin > 1
                ylim([0 ymax])
            end
%             if nargin == 1
%                 xlim([0 50])
%             end
            
            if ~dont_color_adap
                subtitle('Blue: Adapted , Red:Non-Adapted','FontSize',10)
            end
        end

        %Tuning Curve (default s = obj.pre)
        %yaxis is %change in normalized precision. xaxis is frequency. 
        
        function tuning4(obj,ymax,dont_color_adap)
            if nargin < 3
                dont_color_adap = false;
            end
            %see end of method for one more nargin implementation

            [a,~,c,d] = obj.getadaptation();
            prec = c + d;
            
            %Add NaN to prec 
            sizes = size(a);
            for row = 1:sizes(1)
                for col = 1:sizes(2)
                    for z = 1:2
                        if isnan(a(row,col,z))
                            prec(row,col,z) = NaN;
                        end
                    end
                end
            end

           %normalize the data from ms into radians
           if true %normalize
                for f = 1:length(obj.Frequencies)
                    cyclelengthms = 1000/obj.Frequencies(f);
                    for a = 1:length(obj.Amplitudes)
                        prec(f,a,:) = (prec(f,a,:)/cyclelengthms) * 2 * pi;
                    end
                end
           end
            
            
            prec = prec(:,:,2) - prec(:,:,1);

            if obj.HasDuplicates
                prec(1,:) = mean(prec(1:5,:),1);
                prec(2,:) = mean(prec(6:7,:),1);
                prec(3:7,:) = [];
            end

            [~,p1] = obj.scatter_helper;
            for i = 1:length(p1)
                if isnan(p1(i))
                    prec(i) = NaN;
                end
            end

            cmap = jet(length(obj.Amplitudes));
            figure; delete(findall(gcf,'type','annotation'));
            TuningMatrix = prec'; %transpose - turn it into an axf matrix for plotting
            Binary = obj.binaryadapt(obj.pre,obj.cutoff);
            for a = 1:length(obj.Amplitudes)
                if dont_color_adap
                    plot(unique(obj.Frequencies),TuningMatrix(a,:),'-o','Color',cmap(a,:),'MarkerSize',8,'LineWidth',1.5); 
                    hold on
                else
                    plot(unique(obj.Frequencies),TuningMatrix(a,:),'-','Color',cmap(a,:),'LineWidth',1.5)
                    hold on
                end
            end

            legend_str = cellstr(num2str(obj.Amplitudes));
            for i = 1:length(legend_str)
                legend_str{i} = append(legend_str{i},'V');
            end
            legend(legend_str,'Location','northeastoutside','AutoUpdate','off')
            
            if ~dont_color_adap
            for a = 1:length(obj.Amplitudes)
                    freq = unique(obj.Frequencies);
                    adapted_this_amp = zeros(length(unique(obj.Frequencies)));

                    for f = 1:length(unique(obj.Frequencies))
                        if (obj.HasDuplicates) && (f == 1)
                            adapted_this_amp(f) = Binary(f,a);
                        elseif (obj.HasDuplicates)
                            adapted_this_amp(f) = Binary(f+5,a);
                        else
                            adapted_this_amp(f) = Binary(f,a);
                        end

                        if isnan(adapted_this_amp(f))
                            %Do Nothing
                        elseif adapted_this_amp(f)
                            scatter(freq(f),TuningMatrix(a,f),50,[0 0.4470 0.7410],'filled','MarkerFaceAlpha',0.55) %red for adapting
                        else
                            scatter(freq(f),TuningMatrix(a,f),50,[0.6350 0.0780 0.1840],'filled','MarkerFaceAlpha',0.55) %blue for non adapting
                        end
                    end
            end
            end
            
            %X = 0:10:300; Y = 100*ones(1,length(X));
            %plot(X,Y,'--k','LineWidth',2);
            ylabel('Change in normTD'); xlabel('Frequency (Hz)');
            title(append(obj.Name,' Change in TD Curve'), 'FontSize',12,'FontWeight','bold')

            %Include seconds and y and in return you will get the plot 
            %with a ylim of 0 to 100
            if nargin > 1
                ylim([0 ymax])
            end
%             if nargin == 1
%                 xlim([0 50])
%             end
            
            if ~dont_color_adap
                subtitle('Blue: Adapted , Red:Non-Adapted','FontSize',10)
            end
        end

        %Tuning Curve (default s = obj.pre)
        %yaxis is normalized precision for all 30s. xaxis is frequency. 
        
        function tuning5(obj,ymax,dont_color_adap)
            if nargin < 3
                dont_color_adap = false;
            end
            %see end of method for one more nargin implementation
            
            [~,~,total_prec] = obj.scatter2_helper;

            cmap = jet(length(obj.Amplitudes));
            figure; delete(findall(gcf,'type','annotation'));
            TuningMatrix = total_prec'; %transpose - turn it into an axf matrix for plotting
            Binary = obj.binaryadapt(obj.pre,obj.cutoff);
            for a = 1:length(obj.Amplitudes)
                if dont_color_adap
                    plot(unique(obj.Frequencies),TuningMatrix(a,:),'-o','Color',cmap(a,:),'MarkerSize',8,'LineWidth',1.5); 
                    hold on
                else
                    plot(unique(obj.Frequencies),TuningMatrix(a,:),'-','Color',cmap(a,:),'LineWidth',1.5)
                    hold on
                end
            end

            legend_str = cellstr(num2str(obj.Amplitudes));
            for i = 1:length(legend_str)
                legend_str{i} = append(legend_str{i},'V');
            end
            legend(legend_str,'Location','northeastoutside','AutoUpdate','off')
            
            if ~dont_color_adap
            for a = 1:length(obj.Amplitudes)
                    freq = unique(obj.Frequencies);
                    adapted_this_amp = zeros(length(unique(obj.Frequencies)));

                    for f = 1:length(unique(obj.Frequencies))
                        if (obj.HasDuplicates) && (f == 1)
                            adapted_this_amp(f) = Binary(f,a);
                        elseif (obj.HasDuplicates)
                            adapted_this_amp(f) = Binary(f+5,a);
                        else
                            adapted_this_amp(f) = Binary(f,a);
                        end

                        if isnan(adapted_this_amp(f))
                            %Do Nothing
                        elseif adapted_this_amp(f)
                            scatter(freq(f),TuningMatrix(a,f),50,[0 0.4470 0.7410],'filled','MarkerFaceAlpha',0.55) %red for adapting
                        else
                            scatter(freq(f),TuningMatrix(a,f),50,[0.6350 0.0780 0.1840],'filled','MarkerFaceAlpha',0.55) %blue for non adapting
                        end
                    end
            end
            end
            
            %X = 0:10:300; Y = 100*ones(1,length(X));
            %plot(X,Y,'--k','LineWidth',2);
            ylabel('normTD over entire session'); xlabel('Frequency (Hz)');
            title(append(obj.Name,'TD Curve'), 'FontSize',12,'FontWeight','bold')

            %Include seconds and y and in return you will get the plot 
            %with a ylim of 0 to 100
            if nargin > 1
                ylim([0 ymax])
            end
%             if nargin == 1
%                 xlim([0 50])
%             end
            
            if ~dont_color_adap
                subtitle('Blue: Adapted , Red:Non-Adapted','FontSize',10)
            end
        end
       

        %Plot Duplicates
        %A good way to visualize / make sure that averaging them together 
        %is not a bad idea
        function plotduplicates(obj)
            [twoes,fives] = obj.getduplicates;
            %Start with the twoes 5x32xa
            fh = figure; delete(findall(gcf,'type','annotation'));
            for a = 1:length(obj.Amplitudes)
                subplot(2,ceil(length(obj.Amplitudes)/2),a)
                cmap = jet(5);
                for i = 1:5
                    plot(twoes(i,:,a),'-o','Color',cmap(i,:),'MarkerSize',1,'LineWidth',1.5); hold on
                end
                title(append(num2str(obj.Amplitudes(a)),'V'))
            end
            han = axes(fh,'Visible','off');
            han.Title.Visible='on';
            han.XLabel.Visible='on';
            han.YLabel.Visible='on';
            ylabel(han,'Firing Rate (Hz, 1s bins)');
            xlabel(han,'Time (s)');
            sgtitle('Multiple Presentations of 2Hz Stimuli'); hold off
            %Now for the fives 2x32xa
            fh = figure; delete(findall(gcf,'type','annotation'));
            for a = 1:length(obj.Amplitudes)
                subplot(2,ceil(length(obj.Amplitudes)/2),a)
                cmap = jet(2);
                for i = 1:2
                    plot(fives(i,:,a),'-o','Color',cmap(i,:),'MarkerSize',1,'LineWidth',1.5); hold on
                end
                title(append(num2str(obj.Amplitudes(a)),'V'))
            end
            han = axes(fh,'Visible','off');
            han.Title.Visible='on';
            han.XLabel.Visible='on';
            han.YLabel.Visible='on';
            ylabel(han,'Firing Rate (Hz, 1s bins)');
            xlabel(han,'Time (s)');
            sgtitle('Multiple Presentations of 5Hz Stimuli'); hold off
        end


        %Get Precision Data for plotting
        %Input are indices, not acutal Hz or V

        %Cycle30: Rows are cycle#, columns are spike#. Diagonal-ish
        %entries are cycletimes; meaning that spike (column) fired this many
        %seconds after that particular cycle start time (row). Zero
        %that spike is not in that cycle

        %CycleBinary: Same row and column as above. Entries are 1 or 0
        %signifying if spike is in that cycle or not. 
        function [Cycle30,Time30,Cycle30Binary,cyclestarttimes] = getprecisiondata(obj,f,a,phase_shift)
            if nargin == 3
                phase_shift = 180; fprintf('Default shift is 180 degrees\n')
            end
            cyclelength = round(1/obj.Frequencies(f),20);
            shift = phase_shift/360 * cyclelength;
            cyclestarttimes = 0:cyclelength:30-cyclelength;
            spikes = obj.getspikes_indices(f,a);
            spikes = spikes + shift;

            Cycle30 = zeros(length(cyclestarttimes),length(spikes));
            Time30 = zeros(length(cyclestarttimes),length(spikes));
            Cycle30Binary = zeros(length(cyclestarttimes),length(spikes));


            for t = 1:length(cyclestarttimes)
                for n = 1:length(spikes)
                    cycletime = spikes(n) - cyclestarttimes(t);
                    if (0 < cycletime) && (cycletime < cyclelength)
                        Cycle30(t,n) = cycletime;
                        Time30(t,n) = spikes(n);
                        Cycle30Binary(t,n) = 1;
                    end
                end
            end
            %convert to ms
            Cycle30 = Cycle30 * 1000; Time30 = Time30 * 1000;     
        end
        
        %Give back circular statistics for that fxa combination, from s1 to
        %s2 (second of stimulus presentation) (inclusive!)
        %alpha in radians
        %TD are given in ms
        %Outliers have been delt with before the alpha vector was generated
        function [alpha,R,TD] = getcircle(obj,f,a,s1,s2,phase_shift)
            if nargin == 3
                phase_shift = 180; s1 = 1; s2 = 30;
            end
            if nargin == 5
                phase_shift = 180;
            end
            [Cycle30,~,Cycle30Binary,cyclestarttimes] = getprecisiondata(obj,f,a,phase_shift);
            yesCycle30 = zeros(length(cyclestarttimes),1); %Eacy entry is the cycletime of the first spike in that cycle
            Cycle30Indx = sum(Cycle30Binary,2);  %Each entry is the number of spikes detected in that cycle

            cycle1 = ((s1-1) * obj.Frequencies(f))+1;
            cycle2 = s2 * obj.Frequencies(f);

            Cycle30 = Cycle30(cycle1:cycle2,:);
            Cycle30Indx = Cycle30Indx(cycle1:cycle2,:);


            for t = 1:length(Cycle30(:,1))
                Cycle30_plot = nonzeros(Cycle30(t,:)); %A column vector of cycletimess for a particular cycle
                if ~isempty(Cycle30_plot)
                    yesCycle30(t,1) = Cycle30_plot(1);  % Save cycle time for the first spike 
                    assert(Cycle30Indx(t) == length(Cycle30_plot))
                end
            end

            cyclelengthms = 1000/obj.Frequencies(f);
            norm_cycletimes = nonzeros(yesCycle30) / cyclelengthms;

%             outliers = isoutlier(norm_cycletimes, "quartiles", 'ThresholdFactor',2);
%             norm_cycletimes = norm_cycletimes(~outliers);
            
            phasetheta30 = norm_cycletimes * 360;     % Theta in degrees
            polartheta30=deg2rad(phasetheta30);            % Positive theta in radians (for polar histogram)

            alpha = polartheta30;
            R = circ_r(polartheta30);
            TD = (circ_std(polartheta30) / (2 * pi * obj.Frequencies(f)))*1000;

        end

        %Get Precision Data for pre and post adaptation periods.
        %Input are indices, not acutal Hz or V
        function [preCycle30,preTime30,preCycle30Binary,precyclestarttimes,postCycle30,postTime30,postCycle30Binary,postcyclestarttimes] = getprecisionsplit(obj,f,a,phase_shift,pre,post)
            if nargin == 3
                phase_shift = 180; fprintf('Default shift is 180 degrees\n')
                pre = obj.pre;
            end
            if nargin == 4
                pre = obj.pre;
            end

            cyclelength = round(1/obj.Frequencies(f),20);
            shift = phase_shift/360 * cyclelength;
            spikes = obj.getspikes_indices(f,a);
            spikes = spikes + shift;

            precyclestarttimes = 0:cyclelength:pre-cyclelength;
            postcyclestarttimes = 30-post:cyclelength:30-cyclelength;

            preCycle30 = zeros(length(precyclestarttimes),length(spikes));
            preTime30 = zeros(length(precyclestarttimes),length(spikes));
            preCycle30Binary = zeros(length(precyclestarttimes),length(spikes));

            postCycle30 = zeros(length(postcyclestarttimes),length(spikes));
            postTime30 = zeros(length(postcyclestarttimes),length(spikes));
            postCycle30Binary = zeros(length(postcyclestarttimes),length(spikes));


            for t = 1:length(precyclestarttimes)
                for n = 1:length(spikes)
                    cycletime = spikes(n) - precyclestarttimes(t);
                    if (0 < cycletime) && (cycletime < cyclelength)
                        preCycle30(t,n) = cycletime;
                        preTime30(t,n) = spikes(n);
                        preCycle30Binary(t,n) = 1;
                    end
                end
            end

            for t = 1:length(postcyclestarttimes)
                for n = 1:length(spikes)
                    cycletime = spikes(n) - postcyclestarttimes(t);
                    if (0 < cycletime) && (cycletime < cyclelength)
                        postCycle30(t,n) = cycletime;
                        postTime30(t,n) = spikes(n);
                        postCycle30Binary(t,n) = 1;
                    end
                end
            end

            %convert to ms
            preCycle30 = preCycle30 * 1000; preTime30 = preTime30 * 1000;
            postCycle30 = postCycle30 * 1000; preTime30 = preTime30 * 1000;       
        end

        function plotprecision(obj,Hz,V,phase_shift,pre)
            if nargin == 3
                phase_shift = 180; pre = obj.pre;
                fprintf('Default shift is 180 degrees\n')
            end
            if nargin == 4
                pre = obj.pre;
            end
            [f,a] = obj.getindices(Hz,V);
            post = obj.getpost(f,a,pre);
            numcycles = 30*Hz;
            [preCycle30,preTime30,preCycle30Binary,precyclestarttimes,postCycle30,postTime30,postCycle30Binary,postcyclestarttimes] = obj.getprecisionsplit(f,a,phase_shift,pre,post);
            figure; delete(findall(gcf,'type','annotation'));

            subplot(3,6,[1 2 3])
            [Cycle30,Time30,Cycle30Binary,cyclestarttimes] = obj.getprecisiondata(f,a,phase_shift);
            [yesCycle30,n] = obj.plotprecision_helper1(Cycle30,Time30,Cycle30Binary,cyclestarttimes,Hz,phase_shift,numcycles,0);
            title('Entire Session')
            xlim([0,30*Hz]);
            subtitle(append('# First spikes = ',num2str(n)))
            ax = gca; ax.TitleHorizontalAlignment = 'left';



            subplot(3,6,[5 6])
            obj.plotprecision_helper2(yesCycle30,Hz,phase_shift);
            title('Polar Histogram - First Spikes');

            subplot(3,6,[7 8 9])
            numcycles = pre*Hz;
            [preyesCycle30, n_pre] = obj.plotprecision_helper1(preCycle30,preTime30,preCycle30Binary,precyclestarttimes,Hz,phase_shift,numcycles,0);
            %title('Pre-Adaptation Period')
            xlim([1,pre*Hz]);
            subtitle(append('# First spikes = ',num2str(n_pre)))
            ax = gca; ax.TitleHorizontalAlignment = 'left';



            subplot(3,6,[11 12])
            obj.plotprecision_helper2(preyesCycle30, Hz,phase_shift);

            subplot(3,6,[13 14 15])
            numcycles = post*Hz;
            [postyesCycle30, n_post] = obj.plotprecision_helper1(postCycle30,postTime30,postCycle30Binary,postcyclestarttimes,Hz,phase_shift,numcycles,1);
            %title('Post-Adaptation Period')
            xlabel('Cycle Number');
            xlim([(30-post)*Hz+1, 30*Hz]);
            %xticks(1:4);
            %xticklabels(string((30-post)*Hz:(post*Hz)/4:30*Hz))
            subtitle(append('# First spikes = ',num2str(n_post)))
            ax = gca; ax.TitleHorizontalAlignment = 'left';


            subplot(3,6,[17 18])
            obj.plotprecision_helper2(postyesCycle30,Hz,phase_shift);
            %ax = gca;
            %subtitle(ax, 'test')


            sgtitle(append(obj.Name, ' - ',num2str(Hz),'Hz/',num2str(V),'V'), 'FontSize', 12, 'FontWeight','Bold')
        end

        %Plot Precision Helper function
        %Note that what we return here does not have outliers removed yet.
        function [yesCycle30, n] = plotprecision_helper1(obj,Cycle30,Time30,Cycle30Binary,cyclestarttimes,Hz,phase_shift,numcycles,post_bool)

            obj.HasDuplicates;
            yesCycle30 = zeros(length(cyclestarttimes),1); %Eacy entry is the cycletime of the first spike in that cycle
            yesTime30 = zeros(length(cyclestarttimes),1);
            Cycle30Indx = sum(Cycle30Binary,2);  %Each entry is the number of spikes detected in that cycle

            colr = {'b','r','g','y','m','k'};       % Different colours for different spikes in the same cycle
            %left_color = [0 0 0]; right_color = [.5 .5 .5]; %pulse_color = [1 1 1];
            %set(fig,'defaultAxesColorOrder',[left_color; right_color]);
            yyaxis left; xindx = (1:length(cyclestarttimes)); 
            if post_bool
                xindx = xindx + (30*Hz - numcycles);
            end

            for t = 1:length(cyclestarttimes)
                Cycle30_plot = nonzeros(Cycle30(t,:)); %A column vector of cycletimess for a particular cycle
                Time30_plot = nonzeros(Time30(t,:));
                if ~isempty(Cycle30_plot)
                    yesCycle30(t,1) = Cycle30_plot(1);  % Save cycle time for the first spike 
                    yesTime30(t,1) = Time30_plot(1); %save spiketime for first spike of the cycle
                    assert(Cycle30Indx(t) == length(Cycle30_plot))
                    for n = 1:Cycle30Indx(t)
                        scatter(xindx(t),Cycle30_plot(n),colr{n},'filled');hold on  % Plot cycle times in blue (first spike in cycle), red (second spike) etc.
                    end
                end
            end

            n = length(nonzeros(yesCycle30));
            
            %outliers = isoutlier(nonzeros(yesCycle30), "quartiles", 'ThresholdFactor',2);
            %yesCycle30_temp = nonzeros(yesCycle30) .* (ones(length(outliers), 1) - outliers);
            %n = length(nonzeros(yesCycle30_temp));

%             for t = 1:length(cyclestarttimes)
%                 if yesCycle30_temp(t) ~= 0
%                     scatter(xindx(t), yesCycle30_temp(t), colr{1}, 'filled'); hold on
%                 end
%             end
                

%             if ~entire
%                 plot(xindx, nonzeros(yesCycle30), 'b', 'LineWidth', 0.5, 'LineStyle','-','Marker','o','MarkerFaceColor','b')
%             end
            % Cycle Plot Settings:
            ylim([0,(1/Hz)*1000])
            ylabel('Time (ms)')
            %Time30_1SPK = nonzeros(yesTime30);    % Real times for first spike
                %for ISI if I choose to include it in code

            %%%%%%%%%%% Plotting the Sine Wave %%%%%%%%%%%%  
            hold on; fs = 40000; % Sampling frequency (samples per second)
            dt = (1/fs); % Seconds per sample 
            T = (1/Hz);
            ttt = 0:dt:T+dt;
            phasettt=ttt*360*Hz;     % theta in degrees
            % Sine waves for different cycle start (0, 90, 180, or 270)
            shift = deg2rad(phase_shift);
            d = 1 + sin(2*pi*Hz*ttt + pi + shift);
            % Sine wave colour depending on sine wave (grey) vs pulse (white) stimulus
            wave_colr = [.5 .5 .5]; %previously right color
            %wave_colr = pulse_color;
            % Plot settings
            yyaxis right
            if post_bool
                plot(d*numcycles/2 + (30*Hz - numcycles),phasettt,'Color',wave_colr)
            else
                plot(d*numcycles/2,phasettt,'Color',wave_colr);
            end
            ylim([0,360]);
            y_ticks1 = phase_shift:30:360;
            y_ticks2 = [];
            if phase_shift > 0
                y_ticks2 = 30:30:phase_shift;
            end
            yticks(0:30:360)
            yticklabels(cat(2,y_ticks1,y_ticks2))
            ylabel('Phase (deg)')

        end

        function plotprecision_helper2(obj,yesCycle30,Hz,phase_shift)

            %Adding the Polar Histogram
            % Calculate Phase & Polar Data:
            %THIS IS ONLY DONE FOR THE FIRST SPIKE OF EACH CYCLE
            obj.HasDuplicates;
            cyclelengthms = 1000/Hz;
            norm_cycletimes = nonzeros(yesCycle30) / cyclelengthms;

%             outliers = isoutlier(norm_cycletimes, "quartiles", 'ThresholdFactor',2);
%             norm_cycletimes = norm_cycletimes(~outliers);
            
            phasetheta30 = norm_cycletimes * 360;     % Theta in degrees
            polartheta30=deg2rad(phasetheta30);            % Positive theta in radians (for polar histogram)
            
%            circ_plot(polartheta30,'hist',[],20,true,true,'linewidth',2,'color','r');
%            circ_plot(polartheta30,'pretty','.b',1);

            % Plotting Polar Histogram
            polarhistogram(polartheta30,50,'BinLimits',[0,2*pi],'FaceColor','b', 'Normalization','probability')
            y_ticks1 = phase_shift:30:360;
            y_ticks2 = [];
            if phase_shift > 0
                y_ticks2 = 30:30:phase_shift;
            end
            thetaticklabels(cat(2,y_ticks1,y_ticks2))
        end

        %Calculate Fano Factor for Duplicates, first and last s seconds
        %Only 2Hz is analyzed! Not enough duplications of 5Hz!
        %Always a 1x2xa Array!
        %First row is 2. Used to be a second row for fives, was removed
        %First column is first s seconds, second column last s seconds
        function FanoArray = fano(obj,pre)
            if nargin == 1
                pre = obj.pre; 
            end
            if ~obj.HasDuplicates
                error('This Neuron does not have duplicate stimulus presentation')
            end
            first2 = zeros(5,length(obj.Amplitudes)); 
            %A 5 x a matrix with each value being # of spikes during the first s seconds of that f/a presentation
            last2 = zeros(5,length(obj.Amplitudes));
            for f = 1:5
                for a = 1:length(obj.Amplitudes)
                    post = obj.getpost(f,a,pre);
                    total1 = 0;
                    for sec = 1:pre %first
                        n = length(obj.getspikesthatsecondindx(f,a,sec));
                        total1 = total1 + n;
                    end
                    
                    total2 = 0; %last
                    for sec = 31-post:30
                        n = length(obj.getspikesthatsecondindx(f,a,sec));
                        total2 = total2 + n;
                    end
                    first2(f,a) = total1;
                    last2(f,a) = total2;
                end
            end

            %1 x 2 x a Array. First column is first s seconds
            %second column is last s seconds. z stack is amplitudes
            meanarray = zeros(1,2,length(obj.Amplitudes));
            vararray = zeros(1,2,length(obj.Amplitudes));
            for a = 1:length(obj.Amplitudes)
                meanarray(1,1,a) = mean(first2(:,a),1);
                meanarray(1,2,a) = mean(last2(:,a),1);
                vararray(1,1,a) = var(first2(:,a),0,1);
                vararray(1,2,a) = var(last2(:,a),0,1);
            end
            FanoArray = vararray ./ meanarray;
        end

        %Plot Fano
        function plotfano(obj,pre)
            if nargin == 1
                pre = obj.pre;
            end
            fano = obj.fano(pre);
            figure; delete(findall(gcf,'type','annotation'));
            meanfano = mean(fano,3); sd = std(fano,0,3);
            sem = sd ./ sqrt(length(obj.Amplitudes));
            
            plot(meanfano,'.', 'MarkerSize',10,'LineWidth',0.000000001)
            errorbar(meanfano,sem);
            ylabel('Fano Factor'); xlim([0.5 2.5])
            title(append(obj.Name,' Fano Factor - 2Hz'),'FontSize',12);
            subtitle('Mean +/- S.E.M, n=5')
            m1 = append('Pre Adaptation');
            m2 = append('Post Adaptation');
            set(gca, 'XTick',[1 2],'XTickLabel',{m1,m2});
        end

        %interesting implementation trick. See nargin 
        function [yesCycle30] = getfirstspikes(obj,f,a,pre,post,this_is_post_bool)
            if nargin == 3
                [Cycle30,~,Cycle30Binary,cyclestarttimes] = obj.getprecisiondata(f,a,180);
                yesCycle30 = zeros(length(cyclestarttimes),1);
                Cycle30Indx = sum(Cycle30Binary,2);
    
                for t = 1:length(cyclestarttimes)
                    spikes_that_cycle = nonzeros(Cycle30(t,:));
                    if ~isempty(spikes_that_cycle)
                        yesCycle30(t) = spikes_that_cycle(1);
                        assert(Cycle30Indx(t) == length(spikes_that_cycle))
                    end
                end
    
                yesCycle30 = nonzeros(yesCycle30);

            elseif ~this_is_post_bool
                [preCycle30,~,preCycle30Binary,precyclestarttimes,~,~,~,~] = obj.getprecisionsplit(f,a,180,pre,post);
                preyes = zeros(length(precyclestarttimes),1);
                preCycle30Indx = sum(preCycle30Binary,2);

                for t = 1:length(precyclestarttimes)
                    spikes_that_cycle = nonzeros(preCycle30(t,:));
                    if ~isempty(spikes_that_cycle)
                        preyes(t) = spikes_that_cycle(1);
                        assert(preCycle30Indx(t) == length(spikes_that_cycle))
                    end
                end

                yesCycle30 = nonzeros(preyes);
                
            else
                [~,~,~,~,postCycle30,~,postCycle30Binary,postcyclestarttimes] = obj.getprecisionsplit(f,a,180,pre,post);

                postyes = zeros(length(postcyclestarttimes),1);
                postCycle30Indx = sum(postCycle30Binary,2);

                for t = 1:length(postcyclestarttimes)
                    spikes_that_cycle = nonzeros(postCycle30(t,:));
                    if ~isempty(spikes_that_cycle)
                        postyes(t) = spikes_that_cycle(1);
                        assert(postCycle30Indx(t) == length(spikes_that_cycle))
                    end
                end

                yesCycle30 = nonzeros(postyes);

            end

%                 outliers = isoutlier(yesCycle30, "quartiles", 'ThresholdFactor',2);
%                 yesCycle30 = yesCycle30(~outliers);
        end

        %This functions gets the two distributions of angular standard
        %deviations converted to ms. Onen distribution is from a
        %bootstrapping of the pre addaptation period. The other is from a
        %bootstrapping of the post adaptation period. 
        function [TDms_pre,TDms_post] = boot_prec(obj,f,a,phase_shift,pre)
            if nargin == 3
                pre = obj.pre; phase_shift = 180;
            end
            if nargin == 4
                pre = obj.pre;
            end

            post = obj.getpost(f,a,pre);
            sec = 30 - post + 1;

            %Outliers are already removed
            alpha_pre = obj.getcircle(f,a,1,pre,phase_shift);
            alpha_post = obj.getcircle(f,a,sec,30,phase_shift);

            TDrad_pre = bootstrp(10,@circ_std,alpha_pre);
            TDrad_post = bootstrp(10,@circ_std,alpha_post);

            cyclelengthms = 1000/obj.Frequencies(f);
            TDms_pre = (TDrad_pre / (2 * pi)) * cyclelengthms;
            TDms_post = (TDrad_post / (2 * pi)) * cyclelengthms;

        end

        %Matrix were 1 means that you had a significant change in temporal
        %jitter (ms) pre vs post. Using bootstrapping

        %ones means that there was a significant change

        function sig_changes_precision = getboot(obj, phase_shift, pre)
            if nargin == 1
                phase_shift = 180; pre = obj.pre;
            elseif nargin == 2
                pre = obj.pre;
            end

            sig_changes_precision = zeros(length(obj.Frequencies),length(obj.Amplitudes));

            for f = 1:length(obj.Frequencies)
                for a = 1:length(obj.Amplitudes)
                    [TDms_pre,TDms_post] = boot_prec(obj,f,a,phase_shift,pre);

                    [~,p] = ttest2(TDms_pre,TDms_post);

                    correcion_n = length(obj.Frequencies) * length(obj.Amplitudes);
                    target_p = 0.05/correcion_n;

                    sig_changes_precision(f,a) = (p <= target_p);

                end
            end



        end


        %Get the ISI histogram of the neuron.
       
        
        %Get the optimal integer for obj.post such that the number of
        %spikes in the post adaptation period is as close as possible to
        %the number of spikes in the pre adaptation period.

        %CHANGE ME FROM COUNTING THE NUMBER OF SPIKES TO COUNTING THE NUMBER OF FIRST SPIKES !!! 
        function post = getpost(obj,f,a,pre)
            %While I am training GLM, I will change this function and
            %comment out the below
%             n_post = 0; post = 1;
%             if nargin == 3
%                 pre = obj.pre;
%             end
%             
% 
%             n_pre = length(obj.getfirstspikes(f,a,pre,post,false));
% 
%             while (n_post < n_pre) && (post < 21)
%                 n_post = length(obj.getfirstspikes(f,a,pre,post,true));
%                 post = post + 1;
%             end
% 
%             post = post - 1;

              post = 1;
            
%             rng(1000);
%             random_bool = randi([0 1]);
%             if (n_post > n_pre) && random_bool
%                 n_post_temp = n_post - obj.totalspikesthatsecondindx(f,a,s);
%                 if ((n_post_temp - n_pre)^2 < (n_post - n_pre)^2)
%                     post = post - 1;
%                 end
%             end
        end

        %Adaptation Analysis: Entrainment and Precision
        
        %Each matrix is a f x a x 2, where first z stack is the pre adap
        %period, and the second is the post adap period
        %Split into adapting trials and non adapting trials
        %Value is title of array (entrainment in % or precision in radians) 

        function [ent_adap, ent_non, precision_adap, precision_non] = getadaptation(obj,pre,cutoff)
            if nargin == 1
                pre = obj.pre; cutoff = obj.cutoff;
            end

            %Entrainment
            EntrainmentArray = zeros(length(obj.Frequencies),32,length(obj.Amplitudes));
            %f x 32seconds x a
            for a = 1:length(obj.Amplitudes)
                V = obj.Amplitudes(a);
                [~,EntrainmentArray(:,:,a)] = obj.getentrainmentdata(V);
            end
            binary = obj.binaryadapt(pre,cutoff); %f x a

            %Calculate pre and post from the Array
            entrainment_pre = mean(EntrainmentArray(:,1:pre,:),2);
            entrainment_post = zeros(length(obj.Frequencies),1,length(obj.Amplitudes));
            for f = 1:length(obj.Frequencies)
                for a = 1:length(obj.Amplitudes)
                    post = obj.getpost(f,a,pre);
                    entrainment_post(f,1,a) = mean(EntrainmentArray(f,31-post:30,a),2);
                end
            end
            %Modify it to an f x a x 1 matrix (as opposed to freq x 1 x amp)
            entrainment_pre = permute(entrainment_pre,[1 3 2]);
            entrainment_post = permute(entrainment_post,[1 3 2]);

            ent_pre_adap = entrainment_pre .* binary;
            ent_post_adap = entrainment_post .* binary;
            ent_pre_non = entrainment_pre - ent_pre_adap;
            ent_post_non = entrainment_post - ent_post_adap;

            ent_adap = cat(3,ent_pre_adap, ent_post_adap);
            ent_non = cat(3,ent_pre_non, ent_post_non);


            %Precision:
            precision_adap = zeros(length(obj.Frequencies),length(obj.Amplitudes),2);
            precision_non = zeros(length(obj.Frequencies),length(obj.Amplitudes),2);

            for f = 1:length(obj.Frequencies)
                cyclelengthms = (1/obj.Frequencies(f)) * 1000;
                num_cycles_pre = round(1000/cyclelengthms * pre);
                total_cycles = round(30000/cyclelengthms);
                for a = 1:length(obj.Amplitudes)
                    post = obj.getpost(f,a,pre);
                    num_cycles_post = round(num_cycles_pre * post/pre);
                    [Cycle30,~,Cycle30Binary,cyclestarttimes] = obj.getprecisiondata(f,a,180);
                    assert(length(cyclestarttimes) == total_cycles) %sanity check
                    Cycle30_pre = Cycle30(1:num_cycles_pre,:);
                    Cycle30_post = Cycle30(total_cycles - num_cycles_post+1:total_cycles,:);
                    Binary_pre = sum(Cycle30Binary(1:num_cycles_pre,:),2);
                    Binary_post = sum(Cycle30Binary(total_cycles - num_cycles_post+1:total_cycles,:),2);

                    norm_cycletimes_pre = zeros(num_cycles_pre,1);
                    norm_cycletimes_post = zeros(num_cycles_post,1);

                    %Start at cycle 2 to reduce the noise!
                    for cycle = 1:num_cycles_pre
                        if Binary_pre(cycle) ~= 0
                            cycletimes = nonzeros(Cycle30_pre(cycle,:));
                            norm_cycletimes_pre(cycle) = cycletimes(1) / cyclelengthms;
                        end
                    end

                    for cycle = 1:num_cycles_post
                        if Binary_post(cycle) ~= 0
                            cycletimes = nonzeros(Cycle30_post(cycle,:));
                            norm_cycletimes_post(cycle) = cycletimes(1) / cyclelengthms;
                        end
                    end

                    norm_cycletimes_pre = nonzeros(norm_cycletimes_pre);
                    %norm_cycletimes_pre(1) = []; %REMOVE THE FIRST FIRE OF THE FIRST CYCLE AS IT IS USUALLY NOISEY
%                     outliers_pre = isoutlier(norm_cycletimes_pre, "quartiles", 'ThresholdFactor',2);
%                     norm_cycletimes_pre = norm_cycletimes_pre(~outliers_pre);

                    norm_cycletimes_post = nonzeros(norm_cycletimes_post);
%                     outliers_post = isoutlier(norm_cycletimes_post, "quartiles", "ThresholdFactor",2);
%                     norm_cycletimes_post = norm_cycletimes_post(~outliers_post);

                    theta_pre = norm_cycletimes_pre*360;
                    polar_pre = deg2rad(theta_pre);
                    %calculate vector strength (R) and temporal dispersion
                    TempDis_pre = (circ_std(polar_pre) / (2 * pi * obj.Frequencies(f)))*1000;

                    theta_post = norm_cycletimes_post*360;
                    polar_post = deg2rad(theta_post);
                    TempDis_post = (circ_std(polar_post) / (2 * pi * obj.Frequencies(f)))*1000;

                    if isnan(TempDis_pre)
                        TempDis_pre = 0;
                    end
                    if isnan(TempDis_post)
                        TempDis_post = 0;
                    end

                    if binary(f,a) == 1
                        precision_adap(f,a,1) = TempDis_pre;
                        precision_adap(f,a,2) = TempDis_post;
                    elseif binary(f,a) == 0
                        precision_non(f,a,1) = TempDis_pre;
                        precision_non(f,a,2) = TempDis_post;
                    elseif isnan(binary(f,a))
                        %Do Nothing
                    end
                end
            end

            precision_adap = real(precision_adap);
            precision_non = real(precision_non);

            %Clean the output: remove noisey flutter data
%             if obj.HasDuplicates
%                 ent_adap = ent_adap(8:length(obj.Frequencies),:,:);
%                 ent_non = ent_non(8:length(obj.Frequencies),:,:);
%                 precision_adap = precision_adap(8:length(obj.Frequencies),:,:);
%                 precision_non = precision_non(8:length(obj.Frequencies),:,:);
%             end
        end

        function plotadap(obj,normalize,pre,cutoff)
            if nargin == 1
                pre = obj.pre; cutoff = obj.cutoff; normalize = true;
            elseif nargin == 2
                pre = obj.pre; cutoff = obj.cutoff;
            end

            [ent_adap, ent_non, prec_adap, prec_non] = obj.getadaptation(pre,cutoff);

            %Make every weird trial nan (AND ITS NEIGHBOURS)
            sz = size(ent_adap);
            temporary = ent_non(:,:,2) - ent_non(:,:,1);
            for i = 1:sz(1)
                for ii = 1:sz(2)
                    if temporary(i,ii) > 50
                        ent_adap(i,ii,:) = [NaN NaN];
                        ent_non(i,ii,:) = [NaN NaN];
                        prec_adap(i,ii,:) = [NaN NaN];
                        prec_non(i,ii,:) = [NaN NaN];
                    end
                end
            end

%             ent_adap(isnan(ent_adap)) = 0;
%             prec_adap(isnan(prec_adap)) = 0;
%             ent_non(isnan(ent_non)) = 0;
%             prec_non(isnan(prec_non)) = 0;
% 
            binary = obj.binaryadapt();
            for f = 1:length(obj.Frequencies)
                for a = 1:length(obj.Amplitudes)
                    if binary(f,a) == 1
                        ent_non(f,a,:) = [NaN NaN];
                        prec_non(f,a,:) = [NaN NaN];
                    elseif binary(f,a) == 0
                        ent_adap(f,a,:) = [NaN NaN];
                        prec_adap(f,a,:) = [NaN NaN];
                    end
                end
            end


            if normalize
                for f = 1:length(obj.Frequencies)
                    cyclelengthms = 1000/obj.Frequencies(f);
                    for a = 1:length(obj.Amplitudes)
                        prec_adap(f,a,:) = (prec_adap(f,a,:)/cyclelengthms) * 2 * pi;
                        prec_non(f,a,:) = (prec_non(f,a,:)/cyclelengthms) * 2 * pi;
                    end
                end
            end

            %ONLY FOR N3 (STARTS AT 10HZ)
            %Fix weird trial at 30Hz, 3.5V and others 
%             for f = 1:length(obj.Frequencies)
%                 for a = 1:length(obj.Amplitudes)
%                     if ent_non(f,a,2) > ent_non(f,a,1)
%                         ent_non(f,a,2) = ent_non(f,a,1);
%                     end
%                 end
%             end

            %If the post entrainment is 0, remove it from the precision
            %analysis, but keep it in entrainment
            for f = 1:length(obj.Frequencies)
                for a = 1:length(obj.Amplitudes)
                    if ent_adap(f,a,2) == 0
                        prec_adap(f,a,:) = [NaN NaN];
                    end
                    if ent_non(f,a,2) == 0
                        prec_non(f,a,:) = [NaN NaN];
                    end
                end
            end

            ent_adap = reshape(ent_adap,1,[])';
            ent_non = reshape(ent_non,1,[])';
            prec_adap = reshape(prec_adap,1,[])';
            prec_non = reshape(prec_non,1,[])';

            %prec_adap = rad2deg(prec_adap);
            %prec_non = rad2deg(prec_non);

            assert(length(ent_adap) == length(prec_adap))
            assert(length(ent_non) == length(prec_non))

            p = zeros(4,1);

            figure; delete(findall(gcf,'type','annotation'));
            
            %Make every nan in ent a nan in precision
            for i = 1:length(ent_adap)
                if isnan(ent_adap(i))
                    prec_adap(i) = NaN;
                end
                if isnan(ent_non(i))
                    prec_non(i) = NaN;
                end
            end


            subplot(2,2,1);
            Nne = ceil(length(ent_non) / 2);
            Nne2 = Nne - (sum(isnan(ent_non))/2);
            if Nne2 ~= 0
                xx1e = ones(Nne,1); xx2e = 2 * ones(Nne,1);
                xxe = [xx1e xx2e]';
                ent_non2 = ent_non(~isnan(ent_non));
                p(1) = signrank(ent_non2(1:Nne2), ent_non2(Nne2+1:end));
                scatter(cat(1,xx1e,xx2e), ent_non,20,[0 0.0447 0.741], 'filled')
                hold on
                line(xxe, [ent_non(1:Nne) ent_non(Nne+1:end)]','color','#555555')
                xlim([0 3]); xticks([1 2]); xticklabels({'Pre','Post'})
                y1 = ylim;
                ylabel('% Entrainment')
                title('Reliability - Non-Adapting', 'FontSize', 11)
                if round(p(1),3) >= 0.01
                    subtitle(append('p = ',num2str(round(p(1),3)),', n = ', num2str(Nne2)))
                else
                    subtitle(append('p < 0.01, n = ', num2str(Nne2)));
                end

            else
                title('There are no trials of this type or all values are equal to zero')
                y1 = [0 0];
            end
            

            subplot(2,2,2);
            Nnp = ceil(length(prec_non) / 2);
            Nnp2 = Nnp - (sum(isnan(prec_non))/2);
            if Nnp2 ~= 0
                xx1p = ones(Nnp,1); xx2p = 2 * ones(Nnp,1);
                xxp = [xx1p xx2p]';
                prec_non2 = prec_non(~isnan(prec_non));
                p(2) = signrank((prec_non2(1:Nnp2)*100), (prec_non2(Nnp2+1:end)*100));
                scatter(cat(1,xx1p,xx2p), prec_non,20,[0.6350 0.0780 0.1840], 'filled')
                hold on
                line(xxp, [prec_non(1:Nnp) prec_non(Nnp+1:end)]','color','#555555')
                xlim([0 3]); xticks([1 2]); xticklabels({'Pre','Post'})
                if normalize
                    ylabel('Temporal Dispersion (rad)','FontSize',9)
                else
                    ylabel('Temporal Dispersion (ms)', 'FontSize',9)
                end
                title('Precision - Non-Adapting', 'FontSize', 11)
                if round(p(2),3) >= 0.01
                    subtitle(append('p = ',num2str(round(p(2),3)),', n = ', num2str(Nnp2)))
                else
                    subtitle(append('p < 0.01, n = ', num2str(Nnp2)));
                end

                y2 = ylim;
            else
                title('There are no trials of this type or all values are equal to zero')
                y2 = [0 0];
            end


            subplot(2,2,3);
            Ne = ceil(length(ent_adap) / 2);
            Ne2 = Ne - (sum(isnan(ent_adap))/2);
            if Ne2 ~= 0
                x1e = ones(Ne,1); x2e = 2 * ones(Ne,1);
                xe = [x1e x2e]';
                ent_adap2 = ent_adap(~isnan(ent_adap));
                p(3) = signrank(ent_adap2(1:Ne2), ent_adap2(Ne2+1:end));
                scatter(cat(1,x1e,x2e), ent_adap,20,[0 0.0447 0.741], 'filled')
                hold on
                line(xe, [ent_adap(1:Ne), ent_adap(Ne+1:end)]','color','#555555')
                xlim([0 3]); xticks([1 2]); xticklabels({'Pre','Post'})
                ylabel('% Entrainment')
                title('Reliability - Adapting', 'FontSize', 11)
                if round(p(3),3) >= 0.01
                    subtitle(append('p = ',num2str(round(p(3),3)),', n = ', num2str(Ne2)))
                else
                    subtitle(append('p < 0.01, n = ', num2str(Ne2)));
                end
                y3 = ylim;
            else
                title('There are no trials of this type or all values are zero')
                y3 = [0 0];
            end


            subplot(2,2,4);
            Np = ceil(length(prec_adap) / 2);
            Np2 = Np - (sum(isnan(prec_adap))/2);
            if Np2 ~= 0
                x1p = ones(Np,1); x2p = 2 * ones(Np,1);
                xp = [x1p x2p]';
                prec_adap2 = prec_adap(~isnan(prec_adap));
                p(4) = signrank(prec_adap2(1:Np2), prec_adap2(Np2+1:end));
                scatter(cat(1,x1p,x2p), prec_adap,20,[0.6350 0.0780 0.1840], 'filled')
                hold on
                line(xp, [prec_adap(1:Np), prec_adap(Np+1:end)]','color','#555555')
                xlim([0 3]); xticks([1 2]); xticklabels({'Pre','Post'})
                y4 = ylim;
                if normalize
                    ylabel('Temporal Dispersion (rad)','FontSize',9)
                else
                    ylabel('Temporal Dispersion (ms)', 'FontSize',9)
                end
                title('Precision - Adapting', 'FontSize', 11)
                if round(p(4),3) >= 0.01
                    subtitle(append('p = ',num2str(round(p(4),3)),', n = ', num2str(Np2)))
                else
                    subtitle(append('p < 0.01, n = ', num2str(Np2)));
                end
                %ylim([0 7])
            else
                title('There are no trials of this type or all values are zero')
                y4 = [0 0];
            end

            subplot(2,2,2); ylim([min(y2(1),y4(1)), max(y2(2),y4(2))])
            subplot(2,2,4); ylim([min(y2(1),y4(1)), max(y2(2),y4(2))])

            subplot(2,2,1); ylim([min(y1(1),y3(1)), max(y1(2),y3(2))])
            subplot(2,2,3); ylim([min(y1(1),y3(1)), max(y1(2),y3(2))])

            sgtitle(append(obj.Name, ' Adaptation Analysis'), 'FontWeight','Bold', 'FontSize', 14)

        end

        function parallelplot(obj,color_by_adaptation,normalize,pre,cutoff)
            %ADD THE WHITE LINE THAT CREATES THE YMAX FOR EACH !!!!!!!
            %No more averaging! Remove averaging from parallel plots! 

            
            if nargin == 1
                pre = obj.pre; cutoff = obj.cutoff; color_by_adaptation = false; normalize = true;
            elseif nargin == 2
                pre = obj.pre; cutoff = obj.cutoff; normalize = true;
            elseif nargin == 3
                pre = obj.pre; cutoff = obj.cutoff;
            end
            [ent_adap, ent_non, prec_adap, prec_non] = obj.getadaptation(pre,cutoff);

            %Make every weird trial nan (AND ITS NEIGHBOURS)
            sz = size(ent_adap);
            temporary = ent_non(:,:,2) - ent_non(:,:,1);
            for i = 1:sz(1)
                for ii = 1:sz(2)
                    if temporary(i,ii) > 50
                        ent_adap(i,ii,:) = [NaN NaN];
                        ent_non(i,ii,:) = [NaN NaN];
                        prec_adap(i,ii,:) = [NaN NaN];
                        prec_non(i,ii,:) = [NaN NaN];
                    end
                end
            end

%             for f = 1:length(obj.Frequencies)
%                 for a = 1:length(obj.Amplitudes)
%                     if ent_adap(f,a,1) > 120
%                         ent_adap(f,a,1) = 120;
%                     end
%                     if ent_adap(f,a,2) > 120
%                         ent_adap(f,a,2) = 120;
%                     end
%                     if ent_non(f,a,1) > 120
%                         ent_non(f,a,1) = 120;
%                     end
%                     if ent_non(f,a,2) > 120
%                         ent_non(f,a,2) = 120;
%                     end
%                 end
%             end

            if obj.HasDuplicates
                ent_adap(1,:,1) = mean(ent_adap(1:5,:,1),1);
                ent_adap(2,:,1) = mean(ent_adap(6:7,:,1),1);
                ent_adap(1,:,2) = mean(ent_adap(1:5,:,2),1);
                ent_adap(2,:,2) = mean(ent_adap(6:7,:,2),1);
                ent_adap(3:7,:,:) = [];


                ent_non(1,:,1) = mean(ent_non(1:5,:,1),1);
                ent_non(2,:,1) = mean(ent_non(6:7,:,1),1);
                ent_non(1,:,2) = mean(ent_non(1:5,:,2),1);
                ent_non(2,:,2) = mean(ent_non(6:7,:,2),1);
                ent_non(3:7,:,:) = [];


                prec_adap(1,:,1) = mean(prec_adap(1:5,:,1),1);
                prec_adap(2,:,1) = mean(prec_adap(6:7,:,1),1);
                prec_adap(1,:,2) = mean(prec_adap(1:5,:,2),1);
                prec_adap(2,:,2) = mean(prec_adap(6:7,:,2),1);
                prec_adap(3:7,:,:) = [];


                prec_non(1,:,1) = mean(prec_non(1:5,:,1),1);
                prec_non(2,:,1) = mean(prec_non(6:7,:,1),1);
                prec_non(1,:,2) = mean(prec_non(1:5,:,2),1);
                prec_non(2,:,2) = mean(prec_non(6:7,:,2),1);
                prec_non(3:7,:,:) = [];

            end

            %Make every nan in ent a nan in precision
            for i = 1:length(ent_adap)
                if isnan(ent_adap(i))
                    prec_adap(i) = NaN;
                end
                if isnan(ent_non(i))
                    prec_non(i) = NaN;
                end
            end
            
            
            ent = ent_adap + ent_non;
            prec = prec_adap + prec_non;

            freq = unique(obj.Frequencies);

            if normalize
                for f = 1:length(freq)
                    cyclelengthms = 1000/freq(f);
                    for a = 1:length(obj.Amplitudes)
                        prec(f,a,:) = (prec(f,a,:) / cyclelengthms) * 2 * pi;
                    end
                end
            end

            ent = reshape(ent,1,[])';
            prec = reshape(prec,1,[])';

            n = length(freq) * length(obj.Amplitudes);
            
            pp = zeros(n,6); 
            %First four columns is rel pre/post, prec pre/post.
            %Fifth column is freq. 6th column is A vs NA

            pp(:,1) = ent(1:n); pp(:,2) = ent(n+1:end);
            pp(:,3) = prec(1:n); pp(:,4) = prec(n+1:end);
            pp(:,5) = repmat(freq,length(obj.Amplitudes),1);
           

            binary = obj.binaryadapt(pre,cutoff);
            if obj.HasDuplicates
                binary(2:5,:) = [];
                binary(3,:) = [] ;
            end

            pp(:,6) = reshape(binary,1,[]);

            %remove rows of pp where there is a NaN
            for row = 1:length(pp)
                if sum(isnan(pp(row,:))) > 0
                    pp(row,:) = [NaN NaN NaN NaN pp(row,5) NaN];
                end
            end

            %Add the white line for setting y max and min values. 
            if ~normalize
                pp(end+1,:) = [200 200 12 12 NaN NaN];
            else
                pp(end+1,:) = [200 200 1.2 1.2 NaN NaN];
            end
            
            if color_by_adaptation
                figure;
                p = parallelplot(pp,'GroupData',pp(:,6),'LineWidth',2,'FontSize',12);
                p.CoordinateData = [1 2 3 4];
                p.Color = [[0 0.4470 0.7410]; [1 1 1];[0.6350 0.0780 0.1840]];
                p.LegendTitle = 'Adapted or Not';
                set(gcf,'position',[100,100,1000,500]);
                p.CoordinateTickLabels = {'Pre', 'Post', 'Pre','Post'};
                p.DataLabel = "%Entrainment";

            else
                figure;
                p = parallelplot(pp,'GroupData',pp(:,5),'LineWidth',2,'FontSize',12);
                p.CoordinateData = [1 2 3 4];
                p.Color = cat(1,jet(length(freq)), [1 1 1]);
                p.LegendTitle = 'Frequencies';
                set(gcf,'position',[100,100,1000,500]);
                p.CoordinateTickLabels = {'Pre', 'Post', 'Pre','Post'};
                p.DataLabel = "%Entrainment";
            end
           
            title('Parallel Plot')


        end

        function post_list = posts(obj)

            post_list = zeros(length(obj.Frequencies), length(obj.Amplitudes));
            
            for f = 1:length(obj.Frequencies)
                for a = 1:length(obj.Amplitudes)
                    post_list(f,a) = obj.getpost(f,a,obj.pre);
                end
            end

            post_list = string(post_list);

            fprintf(post_list{1:end})
            %fprintf(append('Rows are Frequencies: ', string(obj.Frequencies')))
            %fprintf(append('Columns are Amplitudes: ', string(obj.Amplitudes')))
          
        end

        %Scores vs change in prec
%         prec is just the same but not reshaped to a vector
%         prec all is before the post is minused from the pre. Certain
%         modifications need to be made to whoever recieved prec all as
%         output
        function [scores,prec_reshaped,prec,prec_all] = scatter_helper(obj,normalize,nonlin_out)

            if nargin == 1
                nonlin_out = false; normalize = true;
            elseif nargin == 2
                nonlin_out = false; 
            end

            [a,b,c,d] = obj.getadaptation;
            %Make every weird trial nan (AND ITS NEIGHBOURS)
            sz = size(a);
            temporary = b(:,:,2) - b(:,:,1);
            for i = 1:sz(1)
                for ii = 1:sz(2)
                    if temporary(i,ii) > 50
                        a(i,ii,:) = [NaN NaN];
                        b(i,ii,:) = [NaN NaN];
                        c(i,ii,:) = [NaN NaN];
                        d(i,ii,:) = [NaN NaN];
                    end
                end
            end

            prec = c + d;
            
            %Add NaN to prec when ent is prec
            sizes = size(a);
            for row = 1:sizes(1)
                for col = 1:sizes(2)
                    for z = 1:2
                        if isnan(a(row,col,z))
                            prec(row,col,z) = NaN;
                        end
                    end
                end
            end

           %normalize the data from ms into radians
           if normalize
                for f = 1:length(obj.Frequencies)
                    cyclelengthms = 1000/obj.Frequencies(f);
                    for a = 1:length(obj.Amplitudes)
                        prec(f,a,:) = (prec(f,a,:)/cyclelengthms) * 2 * pi;
                    end
                end
           end
            
            prec_all = prec;
            prec = prec(:,:,2) - prec(:,:,1);

            if obj.HasDuplicates
                prec(1,:) = mean(prec(1:5,:),1);
                prec(2,:) = mean(prec(6:7,:),1);
                prec(3:7,:) = [];
            end

            prec_reshaped = reshape(prec,[],1);

            scores = obj.score2_helper;
            scores = reshape(scores,[],1);


            %FIGURE OUT HOW TO REMOVE OUTLIERS
%             for i = 1:length(prec)
%                 if prec(i) < -2
%                     prec(i) = NaN;
%                 end
%             end

            %Get rid of the nonlinear part if bool
            %by nonlinear part we mean the part where things get weird i.e
            %near the high preference scores
            %Also
            %Sometimes scores are zero when it is a perfect RA
            %In this case; remove from correlation 

            assert(length(scores) == length(prec_reshaped))
                for i = 1:length(scores)
                    if (nonlin_out) && (scores(i)>70)
                        scores(i) = NaN; prec_reshaped(i) = NaN;
                    elseif scores(i) == 0
                        scores(i) = NaN; prec_reshaped(i) = NaN;
                    end
                    %There are more nan is prec than scores
                    if isnan(prec_reshaped(i))
                        scores(i) = NaN;
                    end
                end
        end

        function scatter(obj,normalize,nonlin_out)

            if nargin == 1
                nonlin_out = false; normalize = true;
            elseif nargin == 2
                nonlin_out = false; 
            end

            [scores,prec] = obj.scatter_helper(normalize,nonlin_out);


            mdl = fitlm(scores,prec);
%             r = mdl.Rsquared.Ordinary;
            %p = mdl.coefTest;

            figure;
            mdl.plot
            mdl %#ok<NOPRT> 

%             figure;
%             scatter(scores,prec)
%             title("Preference Score vs Change in Normalized TD")
%             subtitle(append("R2 = ", num2str(r*100),'%', "p value = ", num2str(p)))
%             mdl %#ok<NOPRT> 

        end

        function heatmapraw3(obj)

            [a,b,c,d] = obj.getadaptation;
            prec = c + d;
            ent = a + b;
            
            %Add NaN to prec 
            sizes = size(a);
            for row = 1:sizes(1)
                for col = 1:sizes(2)
                    for z = 1:2
                        if isnan(a(row,col,z))
                            prec(row,col,z) = NaN;
                        end
                    end
                end
            end

           %normalize the data from ms into radians
            for f = 1:length(obj.Frequencies)
                cyclelengthms = 1000/obj.Frequencies(f);
                for a = 1:length(obj.Amplitudes)
                    prec(f,a,:) = (prec(f,a,:)/cyclelengthms) * 2 * pi;
                end
            end

          
            if obj.HasDuplicates
                prec(1,:,:) = mean(prec(1:5,:,:),1);
                prec(2,:,:) = mean(prec(6:7,:,:),1);
                prec(3:7,:,:) = [];
                ent(1,:,:) = mean(ent(1:5,:,:),1);
                ent(2,:,:) = mean(ent(6:7,:,:),1);
                ent(3:7,:,:) = [];
            end

            figure;
            subplot(1,2,1)
            title("Change in Entrainment")
            heatmap((ent(:,:,1)-ent(:,:,2))./ent(:,:,1), 'Colormap', cool, 'CellLabelColor', 'auto')
            colorbar; grid off;
            subplot(1,2,2)
            title("Change in TD")
            heatmap(prec(:,:,2)-prec(:,:,1), 'Colormap', cool, 'CellLabelColor', 'auto')
            colorbar; grid off;

        end

        function [mdl,s1,s2] = score_corr(obj)
            s1 = obj.invadaptmatrixND;
            s1 = reshape(s1,[],1);

            [~,s2] = obj.score2_helper;
            s2 = reshape(s2,[],1);

            s1 = s1./2 + 50; s2 = -1*s2./2;

            mdl = fitlm(s1,s2);
            figure;
            mdl.plot
            mdl %#ok<NOPRT> 
        end

        %Correlate normalized TD over entire session, and pref score for
        %that session (xaxis)
        function [scores,prec_for_scatter,prec] = scatter2_helper(obj)
            prec = zeros(length(obj.Frequencies),length(obj.Amplitudes));


            for f = 1:length(obj.Frequencies)
                cyclelengthms = (1/obj.Frequencies(f)) * 1000;
                for a = 1:length(obj.Amplitudes)
                    first_spks = obj.getfirstspikes(f,a);
                    first_spks = first_spks./cyclelengthms;
                    theta = first_spks * 360;
                    polar = deg2rad(theta);
                    TD = circ_std(polar);

                    prec(f,a) = TD;
                end
            end

            %If duplicates
            if obj.HasDuplicates
                prec(1,:) = mean(prec(1:5,:),1);
                prec(2,:) = mean(prec(6:7,:),1);
                prec(3:7,:) = [];
            end

            scores = obj.score2_helper;
            scores = reshape(scores,[],1);
            prec_for_scatter = reshape(prec,[],1);
           
            [~,p1] = obj.scatter_helper;
            for i = 1:length(p1)
                if isnan(p1(i))
                    prec(i) = NaN; prec_for_scatter(i) = NaN;
                end
            end
        end

        function scatter2(obj)

            [scores,prec] = obj.scatter2_helper;
            figure;
            mdl = fitlm(scores,prec);
            mdl.plot
            mdl %#ok<NOPRT> 
        end

        %Correlate normalized TD over entire session with change in
        %precision post-pre
        function scatter3(obj)
            [~,totalprec] = obj.scatter2_helper;
            [~,changeprec] = obj.scatter_helper;
            figure;
            mdl = fitlm(totalprec,changeprec);
            mdl.plot
            mdl %#ok<NOPRT> 

        end

        %Create a Diagonal plot where the x-axis is preTD and the y-axis is
        %postTD. It is a scatter plot but also has a diagonal line in it,
        %which symbolizes 0 deltaTD. Color by frequency and shape by
        %Amplitude
        function [preTD,postTD,g1,g2,scores] = diagonal_helper(obj)
            [scores,~,~,prec] = obj.scatter_helper();

            %Clean it
            if obj.HasDuplicates
                prec(1,:,:) = mean(prec(1:5,:,:),1);
                prec(2,:,:) = mean(prec(6:7,:,:),1);
                prec(3:7,:,:) = [];
            end

            %Create variables and reshape
            preTD = prec(:,:,1); preTD = reshape(preTD,[],1);
            postTD = prec(:,:,2); postTD = reshape(postTD,[],1);
            assert(length(scores) == length(preTD))
            assert(length(postTD) == length(preTD))

            %Sometimes scores are zero when it is a perfect RA
            %In this case; remove from correlation 
            for i = 1:length(scores)
                if scores(i) == 0
                    scores(i) = NaN; preTD(i) = NaN; postTD(i) = NaN;
                end
                %There are more nan is prec than scores
                if (isnan(preTD(i))) || (isnan(postTD(i)))
                    scores(i) = NaN; preTD(i) = NaN; postTD(i) = NaN;
                end
            end
            
            %g1 is frequency, g2 is amplitude
            g1 = repmat(unique(obj.Frequencies), [length(obj.Amplitudes) 1]);

            g2 = [];
            for a = 1:length(obj.Amplitudes)
                V = obj.Amplitudes(a);
                temporary = repmat(V, [length(unique(obj.Frequencies)) 1]);
                g2 = cat(1,g2,temporary);
            end
        end

        function diagonal(obj)

            [preTD,postTD,g1,g2,~] = obj.diagonal_helper;
            cmap = jet(length(unique(g1)));
            markerShape = ['o' 's' 'd' '^' 'p' 'v' '*'];
            sz = 25;

            figure;
            max1 = max(preTD); max2 = max(postTD);
%             min1 = min(preTD); min2 = min(postTD);
            % plot the diagonal line
            plot([0 max([max1 max2])], [0 max([max1 max2])], 'k--');
            hold on

            for i = 1:length(preTD)
                ii = mod(i,length(unique(g1)));
                if ii == 0
                    ii = length(unique(g1));
                end
                colr = cmap(ii,:); 
                V = g2(i);
                [~,a] = obj.getindices(100,V);
                shape = markerShape(a);

                scatter(preTD(i), postTD(i), sz, shape, 'MarkerFaceColor',colr, 'MarkerEdgeColor',colr)
            end

            % set the axis labels and title
            xlabel('preTD');
            ylabel('postTD');
            title(append(obj.Name,' Disperion Plot'));


            qw{1} = plot(nan, 'o');
            qw{2} = plot(nan, 's');
            qw{3} = plot(nan, 'd');
            qw{4} = plot(nan, '^');
            qw{5} = plot(nan, 'p'); 
            qw{6} = plot(nan, 'v');
            qw{7} = plot(nan, '*');

            leftover = 7 - length(obj.Amplitudes);
            if leftover > 0
                extra = ones(leftover,1); else; extra = [];
            end

            amp_labels = cat(1,obj.Amplitudes,extra);

            legend([qw{1:length(obj.Amplitudes)}], {num2str(amp_labels(1)),num2str(amp_labels(2)), num2str(amp_labels(3)), num2str(amp_labels(4)), num2str(amp_labels(5)), num2str(amp_labels(6)), num2str(amp_labels(7))}, 'location', 'best')

        end

        function [ISIvector, ISIt, ISItplus1] = ISI(obj,Hz,V,s)

            spiketimes = obj.getspikesthatsecond(Hz,V,s);
            n = length(spiketimes);
            ISIvector = zeros(n-1,1);
            for i = 1:n-1
                ISIvector(i) = spiketimes(i+1) - spiketimes(i);
            end

            %Convert to ms
            ISIvector = ISIvector * 1000;

            n = length(ISIvector);
            ISIt = zeros(n-1,1);
            ISItplus1 = zeros(n-1,1);
            for i = 1:n-1
                ISIt(i) = ISIvector(i);
                ISItplus1(i) = ISIvector(i+1);
            end

        end

        function ISIcell = ISI2(obj,Hz,V,s)
            
            ISIcell = cell(10,1); %10 100ms segments in a sec
            spiketimes = obj.getspikesthatsecond(Hz,V,s) - s + 1;

            for i = 1:10
                mask = ((spiketimes>(i-1)*0.1)&(spiketimes<=i*0.1));
                times = spiketimes(mask);
                n = length(times);
                temp_vector = zeros(n-1,1);
                for ii = 1:n-1
                    temp_vector(ii) = times(ii+1) - times(ii);
                end
                if n <= 1
                    temp_vector = 0;
                end
                ISIcell{i} = temp_vector*1000;
            end
        end

        function ISIcell = ISI3(obj,Hz,V,s)
            
            ISIcell = cell(5,1); %5 200ms segments in a sec
            spiketimes = obj.getspikesthatsecond(Hz,V,s) - s + 1;

            for i = 1:5
                mask = ((spiketimes>(i-1)*0.2)&(spiketimes<=i*0.2));
                times = spiketimes(mask);
                n = length(times);
                temp_vector = zeros(n-1,1);
                for ii = 1:n-1
                    temp_vector(ii) = times(ii+1) - times(ii);
                end
                if n <= 1
                    temp_vector = 0;
                end
                ISIcell{i} = temp_vector*1000;
            end
        end

        function plotISI(obj,Hz,V,s,M)

            if nargin == 4
                M = 20;
            end

            ISIvector = obj.ISI(Hz,V,s);

            figure;
            histogram(ISIvector,M);
            xlabel('ISI (ms)')
            ylabel('Frequency')
            titstr = append('ISI Distribution, ',obj.Name,' ', ...
                num2str(Hz),'Hz/', num2str(V),'V, Second: ',num2str(s));
            title(titstr)
        end

        function returnplot(obj,Hz,V,s)


            [~, t, tand1] = obj.ISI(Hz,V,s);

            figure;
            scatter(t,tand1);
            xlabel('ISI t')
            ylabel('ISI t+1')
            titstr = append('ISI (ms) Comparisons, ',obj.Name,' ', ...
                num2str(Hz),'Hz/', num2str(V),'V, Second: ',num2str(s));
            title(titstr)

        end

        %A new getprecision with getspikes2_indices in mind.
        %Input time interval, f and a.
        %Get polar distribution. Also get cycletime vector.
        %Do not plot
        function [alphas,TD,R_direc,normTD,times] = getprecision2(obj,Hz,V,interval,plotflag)

            [f,a] = obj.getindices(Hz,V);

            spiketimes = obj.getspikes2_indices(f,a,interval,true);
            spiketimes = spiketimes.*1000; %in ms
            freq = obj.Frequencies(f);
            %amp = obj.Amplitudes(a);
            cyclelen = 1000/freq; %in ms
            assert(mod(interval(1)*1000,cyclelen)==0) %assert that you are starting at a cyclestart!
            stimlen = (interval(2)-interval(1))*1000;%in ms

            times = [];

            cycletimes = 0:cyclelen:stimlen-cyclelen;
            for cycletime = cycletimes
                spikes = spiketimes(((spiketimes>=cycletime)&(spiketimes<cycletime+cyclelen)));
                if ~isempty(spikes)
                    new_time = spikes(1) - cycletime; %only first cycletime
                    times = cat(1,times,new_time);
                end
            end

            normtimes = (times.*360)./cyclelen;
            alphas = deg2rad(normtimes);
            R_direc = rad2deg(circ_mean(alphas));
            TD = (circ_std(alphas) / (2*pi*freq))*1000; %in ms
            normTD = TD/cyclelen;
            if plotflag
                figure;
                polarhistogram(alphas,50,'BinLimits',[0,2*pi],'FaceColor','b', 'Normalization','probability')
            end
            if length(alphas) < 6
                error('Too Few Spikes')
            end
        end
    end
end