function [tDuty, dutyPct, freqHz] = readPWM(t, v, varargin)
% readPWM - Calcola la duty cycle (%) di un segnale PWM campionato.
%
% Sintassi:
%   [tDuty, dutyPct, freqHz] = pwmDutyCycle(t, v)
%   [tDuty, dutyPct, freqHz] = pwmDutyCycle(t, v, 'Name', Value, ...)
%
% Input:
%   t : vettore tempo [s], colonna o riga
%   v : vettore tensione [V], 0–5 V tipicamente
%
% Name-Value opzionali:
%   'Threshold'       : soglia in V (default: (P5 + P95)/2)
%   'Hyst'            : isteresi come frazione dell’ampiezza (default: 0.05 -> 5%)
%   'SmoothSamples'   : finestra di movmedian (campioni) per ridurre rumore (default: 0 = nessun filtro)
%   'Vlow'            : livello basso atteso (default stimato da percentile 5%)
%   'Vhigh'           : livello alto atteso (default stimato da percentile 95%)
%
% Output:
%   tDuty   : tempo associato a ciascun periodo (mid-cycle) [s]
%   dutyPct : duty cycle per periodo [%]
%   freqHz  : frequenza istantanea per periodo [Hz]
%
% Note:
%   - Richiede che la frequenza di campionamento sia sufficiente (idealmente >= 10–20x della PWM).
%   - Gestisce casi con duty ~100% (assenza di fronte di discesa nel periodo) stimando highTime = periodo.
%   - Per duty ~0% analogamente non si forma un fronte di salita: la misura sarà NaN per quel tratto.

    % --- parsing opzioni ---
    p = inputParser;
    addParameter(p, 'Threshold', []);
    addParameter(p, 'Hyst', 0.05);              % 5% dell’ampiezza
    addParameter(p, 'SmoothSamples', 0);
    addParameter(p, 'Vlow', []);
    addParameter(p, 'Vhigh', []);
    parse(p, varargin{:});
    thrUser   = p.Results.Threshold;
    hystFrac  = p.Results.Hyst;
    smoothN   = p.Results.SmoothSamples;
    vloUser   = p.Results.Vlow;
    vhiUser   = p.Results.Vhigh;

    % --- vettori colonna ---
    t = t(:);
    v = v(:);
    N = numel(t);

    % --- filtratura opzionale per rumorosità ---
    if smoothN > 1
        v = movmedian(v, smoothN);
    end

    % --- stima livelli e soglie ---
    if isempty(vloUser) || isempty(vhiUser)
        vlo = prctile(v, 5);
        vhi = prctile(v, 95);
    else
        vlo = vloUser; vhi = vhiUser;
    end
    if isempty(thrUser)
        thr = (vlo + vhi) / 2;
    else
        thr = thrUser;
    end
    amp = max(vhi - vlo, eps);
    hystV = hystFrac * amp;
    thLow  = thr - hystV/2;
    thHigh = thr + hystV/2;

    % --- logica con isteresi (Schmitt) ---
    logic = false(N,1);
    logic(1) = v(1) > thr;
    for k = 2:N
        if logic(k-1)
            logic(k) = v(k) > thLow;   % resta high finché non scende sotto thLow
        else
            logic(k) = v(k) > thHigh;  % sale a high solo oltre thHigh
        end
    end

    % --- rilevamento fronti ---
    riseIdx = find(diff([false; logic]) == 1);  % fronti di salita
    fallIdx = find(diff([logic; false]) == -1); % fronti di discesa

    if isempty(riseIdx) || numel(riseIdx) < 2
        tDuty   = [];
        dutyPct = [];
        freqHz  = [];
        warning('Non sono stati rilevati periodi sufficienti (>=2 fronti di salita).');
        return;
    end

    % sincronizza liste: togli cadute prima della prima salita, e salite dopo l’ultima caduta
    fallIdx = fallIdx(fallIdx > riseIdx(1));
    if isempty(fallIdx)
        warning('Nessun fronte di discesa dopo la prima salita: duty ~100%% o segnale quasi costante.');
        % si prova comunque con periodi tra salite
        nCycles = numel(riseIdx) - 1;
        tDuty   = nan(nCycles,1);
        dutyPct = nan(nCycles,1);
        freqHz  = nan(nCycles,1);
        for i = 1:nCycles
            r1 = riseIdx(i); r2 = riseIdx(i+1);
            period = t(r2) - t(r1);
            tDuty(i)   = (t(r1) + t(r2)) / 2;
            dutyPct(i) = 100;          % senza caduta nel periodo: assume high pieno
            freqHz(i)  = 1 / period;
        end
        return;
    end
    riseIdx = riseIdx(riseIdx < fallIdx(end));

    % --- misura per ciclo: highTime / period ---
    nCycles = min(numel(riseIdx)-1, numel(fallIdx));
    tDuty   = nan(nCycles,1);
    dutyPct = nan(nCycles,1);
    freqHz  = nan(nCycles,1);

    fi = 1; % indice corrente per fallIdx
    for i = 1:nCycles
        r1 = riseIdx(i);
        r2 = riseIdx(i+1);
        % trova la prima caduta compresa nel periodo [r1, r2)
        while fi <= numel(fallIdx) && fallIdx(fi) < r1
            fi = fi + 1;
        end
        if fi > numel(fallIdx) || fallIdx(fi) > r2
            % nessuna caduta in questo periodo -> duty ~100%
            highTime = t(r2) - t(r1);
        else
            highTime = t(fallIdx(fi)) - t(r1);
        end
        period = t(r2) - t(r1);

        dutyPct(i) = 100 * highTime / max(period, eps);
        freqHz(i)  = 1 / max(period, eps);
        tDuty(i)   = (t(r1) + t(r2)) / 2;  % time tag al centro del periodo
    end
end



