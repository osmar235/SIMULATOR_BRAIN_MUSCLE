# Tons puros de 10, 15 e 20 Hz: conclusão da etapa

A execução local e a auditoria terminaram. Foram 30 sementes de avaliação e três de calibração, 840 condições neurais novas e uma única família de 2.808 testes. O baseline, a c216, os estágios anteriores e o draft v0.2 permaneceram intactos. Não foram processados dados humanos ou participantes reservados.

Os três tons chegam ao EMG de interferência neste teste controlado. A escolha do método, da representação e da faixa espectral altera o contraste detectado. No EEG–EMG de 10 Hz, média e área wavelet detectaram ON-desconectado desde 4,5 s, enquanto Fourier detectou desde 18 s. No EMG–EMG de 20 Hz, Fourier detectou desde 4,5 s na faixa estreita, mas as duas medidas wavelet não detectaram aumento nessa faixa em nenhuma janela; ambas detectaram na banda larga. Essas diferenças de significância não estabelecem, isoladamente, superioridade entre métodos ou interação com frequência.

Em 108 s, a redução de 2,5% foi detectada pelos três métodos no EEG–EMG de interferência nos três tons, e no EMG–EMG de 10/15 Hz. No EMG–EMG de 20 Hz, apenas Fourier detectou essa redução na faixa estreita. Nenhum método detectou reduções de 2,5% ou 5% no retificado nessa faixa. Houve detecções pontuais da própria transmissão no retificado por Fourier, portanto não se deve dizer que o retificado nunca contém informação.

A exceção wavelet em 20 Hz merece documentação explícita: em EMG–EMG, interferência e 108 s, a média wavelet foi 0,46549 com o tom e 0,47485 com o alvo desconectado; a área foi 0,08975 e 0,09749 escalas equivalentes, respectivamente. Assim, não houve aumento positivo nessas medidas estreitas, apesar do pico Fourier e da detecção wavelet na banda larga. Esse contraste de intervenção e a influência da suavização/resolução espectral precisam ser distinguidos de ausência de transmissão. Nenhum parâmetro foi alterado para remover esse resultado.

Para o artigo, esta etapa sustenta um benchmark de recuperação de uma entrada conhecida e documenta limites da mensuração. Ela não resolve por si a validade fisiológica das equações cerebrais nem a calibração força/MVC. O próximo trabalho científico deve separar os efeitos do estimador e da faixa espectral antes de propor novos ajustes neurais. A magnitude da coerência de tons estáveis também não identifica, sozinha, uma origem anatômica compartilhada.

## O teste realizado

Inserimos senoides externas exatas de 10, 15 e 20 Hz, com RMS central igual a 1 e fase definida por semente. Os dois músculos receberam o mesmo comando com atraso de 6 ms e ruídos privados independentes. O EEG de controle contém o tom central e o mesmo fundo e coeficientes de observação B_1 congelados. São testes do caminho neuromuscular e da observação sob entrada conhecida, não novas soluções de frequência das equações intrínsecas M1/PMRF. A pureza espectral e as razões de potência dos ganhos foram verificadas independentemente.

As amplitudes foram 100%, 97,5% e 95%; o controle de redução zero repetiu 100% com novas realizações privadas e de fundo EEG. Mantivemos as janelas úteis de 4,5, 9, 18, 48 e 108 s, aninhadas nos mesmos registros de 120 s. Fourier usa Hann de 1 s e bins de 1 Hz. A janela de 4,5 s mantém a sobreposição final de 0,5 s prevista no protocolo anterior. A wavelet usa Morlet 6 e dj 1/8, sem busca de outro suavizador.

A análise larga preserva alfa [5,13) Hz para 10 Hz e beta [13,30) Hz para 15/20 Hz. A análise estreita usa bins Fourier f-1, f, f+1 e escalas wavelet dentro de [f-1,5,f+1,5) Hz, com os nós de suporte para interpolação. O probe EEG limpo é secundário e usa somente a faixa estreita, pois seu espectro largo tem frequências sem potência e não deve produzir coerência por divisão de vazamento numérico.

## Controle apropriado para tons puros

O controle principal deixa o primeiro sinal com o tom e retira a modulação oscilatória do músculo-alvo, mantendo ativação tônica e o ruído privado. A calibração usa seis pares de três sementes CAL, com o alvo SEM tom, específicos por ganho/frequência/modalidade/faixa/janela/representação. O limiar gaussiano é o percentil 95 dos pixels por escala. Baseline é reutilizado para o sham e a desconexão. Assim, a diferença de área pode incorporar a calibração específica do ganho, não apenas mudança sobre um único corte universal.

Fases fixas independentes na mesma frequência podem ter coerência temporal alta. Por isso, o pareamento entre sementes com o mesmo tom não foi usado como nulo de transmissão nem para calibrar cortes. Ele aparece como diagnóstico descritivo. A associação testada é ON menos alvo desconectado, não uma prova de origem anatômica comum em humanos. A desconexão também altera o espectro marginal do alvo; esse é um contraste de intervenção no modelo, não um nulo de espectros marginais perfeitamente preservados.

## Menor janela testada com transmissão detectada

Faixa estreita, 30 pares de sementes, com o mesmo critério Holm2808 para toda a matriz. Cada célula é o menor tempo testado com diferença positiva ON-desconectado detectada; não é recomendação universal de coleta.

| Modalidade | Tom (Hz) | Fourier bruto | Wmean bruto | Área bruto | Fourier retif. | Wmean retif. | Área retif. |
| --- | --- | --- | --- | --- | --- | --- | --- |
| EEG_EMG | 10 | 18 | 4.5 | 4.5 | não detectada | não detectada | não detectada |
| EEG_EMG | 15 | 4.5 | 4.5 | 4.5 | 48 | não detectada | não detectada |
| EEG_EMG | 20 | 4.5 | 4.5 | 4.5 | 18 | não detectada | não detectada |
| EMG_EMG | 10 | 4.5 | 4.5 | 4.5 | não detectada | não detectada | não detectada |
| EMG_EMG | 15 | 4.5 | 4.5 | 4.5 | não detectada | não detectada | não detectada |
| EMG_EMG | 20 | 4.5 | não detectada | não detectada | 108 | não detectada | não detectada |

## Menor redução detectada em 108 s

Entre os valores de 2,5% e 5% testados na faixa estreita:

| Modalidade | Tom (Hz) | EMG | Fourier | Média wavelet | Área calibrada |
| --- | --- | --- | --- | --- | --- |
| EEG_EMG | 10 | interference | 2.5% | 2.5% | 2.5% |
| EEG_EMG | 10 | rectified | não detectada | não detectada | não detectada |
| EEG_EMG | 15 | interference | 2.5% | 2.5% | 2.5% |
| EEG_EMG | 15 | rectified | não detectada | não detectada | não detectada |
| EEG_EMG | 20 | interference | 2.5% | 2.5% | 2.5% |
| EEG_EMG | 20 | rectified | não detectada | não detectada | não detectada |
| EMG_EMG | 10 | interference | 2.5% | 2.5% | 2.5% |
| EMG_EMG | 10 | rectified | não detectada | não detectada | não detectada |
| EMG_EMG | 15 | interference | 2.5% | 2.5% | 2.5% |
| EMG_EMG | 15 | rectified | não detectada | não detectada | não detectada |
| EMG_EMG | 20 | interference | 2.5% | não detectada | não detectada |
| EMG_EMG | 20 | rectified | não detectada | não detectada | não detectada |

Os achados em todas as durações e na banda larga estão nas figuras e nos CSVs completos. A ausência de detecção de redução pequena não implica ausência do tom: coerência é uma medida normalizada e, no caso ideal sem ruído, é invariante a ganho positivo. Fundos fixos, ruídos privados e não linearidade do pool tornam o experimento real mais complexo do que escalar duas senoides sem ruído. A diferença entre um resultado significativo e outro não significativo não estabelece diferença entre métodos. Há 85 contrastes diretos corrigidos no arquivo separado, com direção, efeito e intervalo.

## Diagnóstico de pareamento de fases

Coerência Fourier média em 108 s, interferência e faixa estreita. Sem teste adicional de igualdade entre estas colunas:

| Modalidade | Tom (Hz) | Par compartilhado | Alvo desconectado | Outra semente, mesma frequência |
| --- | --- | --- | --- | --- |
| EEG_EMG | 10 | 0.1365 | 0.0116 | 0.1384 |
| EEG_EMG | 15 | 0.2989 | 0.0120 | 0.2966 |
| EEG_EMG | 20 | 0.3961 | 0.0104 | 0.3957 |
| EMG_EMG | 10 | 0.8250 | 0.0091 | 0.8238 |
| EMG_EMG | 15 | 0.7145 | 0.0103 | 0.7176 |
| EMG_EMG | 20 | 0.7790 | 0.0092 | 0.7743 |

A simulação matemática de referência reproduziu coerência 1 para duas senoides com fases independentes e fixas na mesma frequência. O diagnóstico entre sementes verifica como esse problema aparece na cadeia com ruído e músculos. Isso limita a atribuição de origem compartilhada a partir da magnitude da coerência de um único registro de tom estável; não nega que outro desenho, por exemplo com informação de fase entre repetições, possa distinguir origens. Não rotular automaticamente a coluna de outra semente como falso positivo do contraste de desconexão.

## Controles de redução zero e cobertura de pixels

Após Holm2808 houve 0/474 rejeições no controle de redução zero e 40/474 nominais. Não transformar ausência de rejeições corrigidas em garantia global de erro. Fonte, tom, fases e janelas são pareados e vários testes são dependentes.

Cobertura local de pixels no alvo desconectado, sem confundir com erro do teste entre condições:

| Modalidade | Método de área | Faixa de cobertura | Janelas |
| --- | --- | --- | --- |
| EEG_EMG | area_calibrated | 3.44 a 7.71% | todas |
| EEG_EMG | Ucal1000 | 4.70 a 6.43% | 9 s |
| EEG_EMG | Uar1_30 | 10.63 a 45.87% | 9 s |
| EMG_EMG | area_calibrated | 2.70 a 7.76% | todas |
| EMG_EMG | Ucal1000 | 4.04 a 5.89% | 9 s |
| EMG_EMG | Uar1_30 | 41.71 a 54.61% | 9 s |

A área gaussiana calibrada permanece principal. Ucal e AR1 são sensibilidades apenas na faixa estreita de 9 s. O AR1 original usa percentil 95 das medianas temporais de 30 mapas por escala, diferente de um percentil local de pixels. Foram 45.360 pares AR1 de treinamento e 15.120 pares novos de verificação. Não repetimos 300 substitutos ou AR1 em todas as durações. Um corte com mais pixels acima dele não demonstra maior sensibilidade com erro igualado.

## Comportamento motor com parâmetros fixos

Médias por semente na condição basal, sem qualquer compensação de taxa ou recrutamento:

| Pool | Tom (Hz) | Taxa média (Hz) | Unidades ativas, intervalo |
| --- | --- | --- | --- |
| A | sem tom | 28.2405 | 72 a 72 |
| A | 10 | 28.2098 | 72 a 72 |
| A | 15 | 28.2057 | 72 a 72 |
| A | 20 | 28.1941 | 72 a 72 |
| B | sem tom | 28.2410 | 72 a 72 |
| B | 10 | 28.2103 | 72 a 72 |
| B | 15 | 28.2063 | 72 a 72 |
| B | 20 | 28.1942 | 72 a 72 |

As diferenças de comportamento entre frequências podem depender do pool, do observador, do fundo EEG e da faixa de análise. Não foi realizado teste formal de interação entre frequências, modalidades ou faixas, nem pareamento posterior de taxa/recrutamento para favorecer um resultado.

## Limitações e uso científico

Os dois pools são agonistas idealizados com os mesmos parâmetros e banco de potenciais, sem diafonia ou heterogeneidade anatômica adicional. A entrada é uma senoide externa controlada, não um novo ritmo fisiológico produzido pelo cérebro do modelo. Os coeficientes EEG foram transferidos, sem nova validação humana. Não interpretar os resultados como validação anatômica, causalidade humana ou amplitude EEG em microvolts.

Os testes usam mudanças de escores brutos pareados. Não são o antigo escore relativo às 29 fontes cruzadas. Trinta sementes não são participantes, e as seis combinações CAL não são seis observações independentes. A enumeração exata de 2^30 sinais é condicional à hipótese de simetria conjunta; os intervalos bootstrap 5.000 são pontuais e não integram a incerteza dos três CAL. Janelas são aninhadas e as frequências compartilham realizações privadas. Nenhum destes fatos aumenta o N.

A família é própria desta etapa. Não há um controle global de 5% sobre todas as etapas históricas do projeto. Nenhum subconjunto foi escolhido para ajustar parâmetros, SNR, ganho ou cortes após os resultados. Espectros de coerência, fase e harmônicos são descritivos e não receberam testes extras. Perda na frequência original depois de retificação não deve ser confundida com ausência de toda estrutura em frequências harmônicas. Força/MVC permanece experimental e HP250 continua excluído.

## Entrega

As oito figuras cobrem sinais, espectros, transmissão, reduções, fases, banda larga versus faixa estreita, cobertura no alvo desconectado e espectros descritivos de coerência. `ALL_2808_TESTS.csv` e `INFERENCE_VECTORS.npz` contêm a matriz completa. `INPUT_TONE_AUDIT.csv` documenta frequência/RMS/pureza e `NEURAL_FEATURES.csv` os resultados motores. `VERIFICATION.json` registra a auditoria independente, reprodução neural e comparação com o AR1 literal. O ZIP permite replay estatístico e figuras sem redistribuir todos os sinais neurais; os 840 registros completos ficam no projeto local com hashes e receitas.
