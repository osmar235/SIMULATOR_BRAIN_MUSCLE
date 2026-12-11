# Suavização wavelet em 40 Hz — 6 de dezembro de 2026

Análise concluída localmente nos registros sintéticos salvos: 30 sementes de avaliação, CAL801–803, sete variantes e janelas úteis de 4,5/9/18/48/108 s. Sem novas simulações neurais, ajustes do modelo, acesso a dados humanos ou participantes reservados. Baseline, c216, etapas e drafts anteriores preservados.

**Conclusão:** os mesmos ajustes que recuperaram a associação em 20 Hz não a recuperaram em 40 Hz. Nenhuma das sete variantes apresentou aumento positivo corrigido ON-desconectado pela média wavelet ou pela fração de área, nem na faixa estreita nem em30–50 Hz, em nenhuma das cinco janelas. Todos os 140 contrastes médios de associação foram negativos. Isso descreve a resposta dessas estatísticas ao controle de intervenção; não significa que o tom não chegou ao EMG. A referência Fourier nos mesmos registros mantém o pico de 40 Hz.

Em108 s, a média wavelet estreita original foi 0,36896 com o tom nos dois pools e 0,38512 com o alvo sem tom (diferença −0,01615). Metade da suavização entre escalas produziu diferença −0,01932; nenhuma suavização entre escalas, −0,02000; Morlet 12, −0,01619. A área de Morlet 12 ficou mais próxima de zero que a original, mas não mostrou aumento positivo. Houve 13 mudanças diretas corrigidas frente ao original, pequenas e em sentidos distintos; nenhuma resolveu a não detecção.

O diagnóstico delimitou o que esses sete ajustes conseguem fazer, sem demonstrar uma causa única da falha em 40 Hz. Mesmo retirando a suavização entre escalas, a resposta de potência do nó próximo de 40 Hz ainda tem largura efetiva de 10,70 Hz, frente aos 3 Hz da faixa resumida. O padrão original tem 14,75 Hz de largura. O desvio-padrão temporal do suavizador é 0,0242 s no original e 0,0484 s em tempo x2. Estender o registro para108 s acrescenta valores locais ao resumo; não transforma esse suavizador em uma janela de108 s.

Antes de qualquer ajuste neural, o próximo contraste metodológico indicado é comparar Fourier e wavelet com resolução espectral e tempo efetivo de média explicitamente comparáveis, mantendo controles e parâmetros congelados. Esta etapa não escolhe um novo estimador principal nem promove uma candidata. A ausência de recuperação em 40 Hz também impede generalizar a melhora observada em20 Hz para toda a faixa beta/gama.

## Comparação executada

O diagnóstico repete o de 20 Hz no EMG–EMG de interferência: original, grade densa, nó centralizado em 40 Hz, tempo x2, metade da suavização entre escalas, nenhuma suavização entre escalas e Morlet 12 com fator temporal pela metade. A suavização temporal permanece ativa em todos. O filtro dos registros continua 5–180 Hz. A única intervenção está na análise; a entrada, o pool, o ruído e os potenciais de unidade motora não mudam.

Faixa estreita: médias nos bins 39/40/41 Hz e área [38,5;41,5). Faixa larga: médias 30..49 Hz e área [30;50). O corte localpixel95 é recalculado em cada variante/janela nos mesmos seis pareamentos de três CAL, com fonte contendo o tom e alvo sem o tom; nenhum corte é ajustado nas 30 sementes de avaliação. Área é fração de pixels das escalas selecionadas, não número de escalas. O sham mantém o comando e muda somente realizações privadas, reutilizando o corte basal.

## Menor janela testada com transmissão detectada

Associação é aumento positivo ON menos alvo sem tom. São os menores tempos TESTADOS dentro desta matriz, não estimativas contínuas de duração mínima ou recomendações universais de coleta.

| Variante | Estreita: média | Estreita: área | Larga: média | Larga: área |
| --- | --- | --- | --- | --- |
| legacy | não detectada | não detectada | não detectada | não detectada |
| dense_grid | não detectada | não detectada | não detectada | não detectada |
| centered_grid | não detectada | não detectada | não detectada | não detectada |
| time_x2 | não detectada | não detectada | não detectada | não detectada |
| scale_half | não detectada | não detectada | não detectada | não detectada |
| scale_none | não detectada | não detectada | não detectada | não detectada |
| morlet12 | não detectada | não detectada | não detectada | não detectada |

## Efeitos em 108 s na faixa estreita

| Variante | Métrica | ON | Alvo sem tom | Diferença | p Holm400 | p mudança vs original |
| --- | --- | --- | --- | --- | --- | --- |
| legacy | wavelet_mean | 0.36896 | 0.38512 | -0.01615 | 1 | — |
| legacy | area_fraction | 0.04000 | 0.04920 | -0.00920 | 1 | — |
| dense_grid | wavelet_mean | 0.34806 | 0.36278 | -0.01473 | 1 | 0.0007494 |
| dense_grid | area_fraction | 0.04092 | 0.04975 | -0.00884 | 1 | 1 |
| centered_grid | wavelet_mean | 0.35882 | 0.37430 | -0.01547 | 1 | 0.000215 |
| centered_grid | area_fraction | 0.04113 | 0.04940 | -0.00827 | 1 | 1 |
| time_x2 | wavelet_mean | 0.27294 | 0.28689 | -0.01395 | 1 | 0.0001085 |
| time_x2 | area_fraction | 0.03975 | 0.04973 | -0.00999 | 1 | 1 |
| scale_half | wavelet_mean | 0.41194 | 0.43126 | -0.01932 | 1 | 0.01474 |
| scale_half | area_fraction | 0.04154 | 0.04944 | -0.00789 | 1 | 1 |
| scale_none | wavelet_mean | 0.43822 | 0.45822 | -0.02000 | 1 | 0.04804 |
| scale_none | area_fraction | 0.04251 | 0.05014 | -0.00763 | 1 | 1 |
| morlet12 | wavelet_mean | 0.35989 | 0.37608 | -0.01619 | 1 | 1 |
| morlet12 | area_fraction | 0.04427 | 0.04822 | -0.00395 | 1 | 0.1675 |

Há 13 contrastes diretos corrigidos em CORRECTED_DIRECT_CONTRASTS.csv, com direção, efeito e intervalo. Diferença entre significativo e não significativo, sozinha, não demonstra diferença entre variantes. Os contrastes diretos usam mudanças pareadas da associação em unidades comuns, sem normalização pelo desvio-padrão CAL. Mudanças na área incluem o efeito do novo corte CAL.

## Resolução efetiva

| Variante | Nó próximo 40 (Hz) | Escalas estreitas | Largura efetiva (Hz) | SD temporal em 40 (s) |
| --- | --- | --- | --- | --- |
| legacy | 39.230 | 1 | 14.75 | 0.02420 |
| dense_grid | 40.379 | 2 | 16.55 | 0.02420 |
| centered_grid | 40.000 | 1 | 15.05 | 0.02420 |
| time_x2 | 39.230 | 1 | 14.75 | 0.04840 |
| scale_half | 39.230 | 1 | 11.45 | 0.02420 |
| scale_none | 39.230 | 1 | 10.70 | 0.02420 |
| morlet12 | 38.834 | 1 | 12.60 | 0.02396 |

A faixa final de 3 Hz é aplicada depois da formação e suavização dos espectros. Ela não restringe a entrada dos filtros àquela faixa. Original e tempo x2 têm resposta de potência estacionária idêntica. A grade densa muda a amostragem e o arredondamento do kernel discreto, sem estreitar a wavelet intrínseca. A centralização muda o alinhamento. Morlet 12 é estimador customizado, sem usar constantes analíticas de significância de Morlet6; o corte vem de CAL. Resolução temporal intrínseca e largura espectral não podem ser tratadas como independentes.

## Detecção e posição do pico são perguntas diferentes

Máximos descritivos dentro de 30–50 Hz em 108 s, sem p-valores por frequência:

| Variante | Máximo ON (Hz) | Máximo ON-alvo sem tom (Hz) | Valor máximo do contraste |
| --- | --- | --- | --- |
| legacy | 30.250 | 30.250 | -0.00823 |
| dense_grid | 31.137 | 49.427 | -0.00828 |
| centered_grid | 30.844 | 30.844 | -0.00952 |
| time_x2 | 32.988 | 30.250 | -0.00784 |
| scale_half | 32.988 | 30.250 | -0.00489 |
| scale_none | 32.988 | 42.781 | -0.00378 |
| morlet12 | 32.655 | 32.655 | -0.01178 |

A faixa sombreada das figuras é a região de resumo e não um intervalo de confiança do pico. Recuperar associação nessa faixa não garante que o máximo da coerência local se alinhe a40 Hz. A coerência é uma razão entre espectros cruzados e autoespectros; a mistura espectral e o fundo motor podem deslocar o máximo. Média local de razões tem viés finito dependente do espectro e da suavização. Os pares ON/OFF também alteram as potências marginais. O pico Fourier original de 40 Hz aparece somente como referência descritiva nas figuras; não foi retestado nem usado para escolher parâmetros.

## Estatística, controles e limites

Uma família NOVA Holm400 a 0,05: 140 associações, 140 controles de redução zero e 120 contrastes diretos frente ao original. As famílias antigas Holm1300/2808 ficam intactas. Não há controle de erro global sobre todas as etapas históricas nem teste formal de interação 20 versus 40 Hz. Esta é análise exploratória, com os mesmos participantes computacionais já estudados; não é confirmação em novas sementes.

Teste exato dos 2^30 sinais sob simetria conjunta dos 30 pares; bootstrap 5.000 pareado com intervalos pontuais, condicional ao conjunto pequeno de CAL. Trinta sementes não são participantes humanos; seis pares CAL não são seis indivíduos independentes. Pixels, variantes e janelas aninhadas não aumentam N.

Controles de redução zero: **0/140 rejeições após correção** e **2/140 nominais**. Cobertura de pixels no alvo sem tom, agrupando ambas as faixas e janelas:

| Variante | Faixa de cobertura |
| --- | --- |
| legacy | 4.21–6.19% |
| dense_grid | 4.17–5.66% |
| centered_grid | 4.21–5.72% |
| time_x2 | 4.09–5.54% |
| scale_half | 4.27–6.04% |
| scale_none | 4.39–6.09% |
| morlet12 | 4.44–5.75% |

Cobertura de pixels não é taxa de falso positivo dos testes pareados e não substitui validação externa de erro. Não foram refeitos AR1/Monte Carlo, testes de redução 2,5%/5%, EEG–EMG ou EMG retificado nesta extensão: o escopo corresponde ao diagnóstico de suavização em 20 Hz. Não há nova frequência fisiológica gerada por M1/PMRF; 40 Hz é um probe externo conhecido. Nenhuma nova candidata foi promovida. Força/MVC permanece experimental; HP250 excluído.

## Reprodução e entrega

A auditoria independente verificou os 400 vetores, p-valores exatos e Holm por statsmodels, todos os 35 arquivos de escores, as sete reconstruções de cortes CAL em 9 s e a equivalência com o processamento original de 40 Hz nas cinco janelas/faixas. A resposta real da CWT a40 Hz foi conferida com a resposta analítica nas sete variantes. Arquivos anteriores e baseline/c216 foram conferidos por hash.

python -B replay_results.py reproduz a estatística com Python e NumPy, sem projeto anterior ou dados humanos. python -B plot.py refaz as quatro figuras PNG/SVG usando apenas arquivos do pacote e NumPy/Matplotlib. Para repetir as CWTs dos registros, run_all.py requer o projeto local completo e as entradas registradas, sem gerar neurônios novos.

Figuras: 01 resposta efetiva;02 espectros de coerência;03 efeitos nas cinco janelas;04 cobertura de pixels do alvo sem tom. Todos os escores, cortes e dados derivados acompanham o ZIP. Sinais completos continuam nas etapas originais com hashes preservados. O checkpoint e o adendo do manuscrito apontam para este relatório sem reescrever o draft.
