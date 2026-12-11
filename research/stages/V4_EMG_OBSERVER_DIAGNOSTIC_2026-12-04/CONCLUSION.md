# Diagnóstico do EMG: a ordem de retificação importa

04/12/2026. Tudo calculado no computador do pesquisador, a partir dos mesmos
144rasters do benchmark anterior. Nenhum novo disparo, fonte, nulo, parâmetro
neural, seed ou dado humano foi gerado/analisado. Baseline e c216 preservados.

**No banco original, a recuperação PMRF mudou de [0, 0, 0] para [12, 12, 12] sementes
ao trocar o módulo da soma pela soma dos módulos unitários, na ordem
V4/c216/MyoGen72. São as mesmas realizações neurais.**
O potencial idêntico deixou a recuperação no módulo do agregado em[1, 0, 0];
preservando pesos energéticos originais com forma comum, em[0, 0, 0].
A heterogeneidade dos potenciais não é necessária para a falta de recuperação
consistente do retificado neste cenário. Sua composição ainda altera magnitudes.

## O que cada observação representa

`u_i=L(k_i * spikes_i)`, com os mesmos filtros lineares do benchmark.

- Interferência: `Σu_i`, soma assinada dos potenciais.
- Retificado do agregado: `|Σu_i|`, operação aplicada a uma derivação composta.
- Controle unitário: `Σ|u_i|`, exige acesso separado às fontes unitárias;
  não é uma saída de EMG superficial proposta para substituir a anterior.

O controle unitário remove oposição de sinais entre unidades na soma final,
mas retém efeitos temporais/filtros dentro de cada unidade. A intervenção
também muda uma transformação não linear: não demonstra isoladamente uma
causa biológica única nem permite chamar a diferença de “informação perdida”.

H=bancoA20mm_disk5 original; C=mesmo potencialMU00 em todas as unidades;
W=formaMU00 escalada pela razão de normasL2 original/MU00. W preserva a energia
dos potenciais antes de filtrar, não toda a PSD, geometria ou amplitude após
filtragem. C modifica forma e pesos relativos; W é a sensibilidade que mantém
aqueles pesos energéticos. Nenhum foi escolhido por coerência.

MantidosLP180Hz5kHz, descarte1spre, saída1kHz eBP5–180Hz zero-phase, módulo
depois. Cada onda unitária foi calculada completa antes da retificação.
Mesmo ponto sintético~28Hz/72ativas; o DCexterno do benchmark já era diferente
da configuração c216 fisiológica. Não se alterou esse ponto neste diagnóstico.

## Detecção principal, banco H

110s analisados de cada registro120s, fontes juntas; sementes detectadas
apósHolm24 por banco/semente/condição:

| Fonte | Observação | V4 | c216 | MyoGen72 |
|---|---|---:|---:|---:|
| M1 | Disparos agregados | 12/12 | 12/12 | 12/12 |
| M1 | Interferência | 12/12 | 12/12 | 12/12 |
| M1 | \|Σu\|, módulo da soma | 12/12 | 11/12 | 11/12 |
| M1 | Σ\|u\|, soma dos módulos unitários | 12/12 | 12/12 | 12/12 |
| PMRF | Disparos agregados | 12/12 | 12/12 | 12/12 |
| PMRF | Interferência | 12/12 | 12/12 | 10/12 |
| PMRF | \|Σu\|, módulo da soma | 0/12 | 0/12 | 0/12 |
| PMRF | Σ\|u\|, soma dos módulos unitários | 12/12 | 12/12 | 12/12 |

## Potencial comum e sensibilidade de pesos: PMRF

| Banco | Observação | V4 | c216 | MyoGen72 |
|---|---|---:|---:|---:|
| C | Interferência | 12/12 | 12/12 | 12/12 |
| C | \|Σu\|, módulo da soma | 1/12 | 0/12 | 0/12 |
| C | Σ\|u\|, soma dos módulos unitários | 12/12 | 12/12 | 12/12 |
| W | Interferência | 12/12 | 12/12 | 12/12 |
| W | \|Σu\|, módulo da soma | 0/12 | 0/12 | 0/12 |
| W | Σ\|u\|, soma dos módulos unitários | 12/12 | 12/12 | 12/12 |

No controleC, uma detecção isolada V4 não caracteriza recuperação consistente.
Os efeitos médios de ligar PMRF no módulo do agregado têm ICs incluindo zero
em todos os bancos/perfis. Isso não demonstra equivalência ou efeito exatamente
zero. As contagens nominais e corrigidas completas,
incluindo M1 e as duas condições de ausência por fonte, estão emTRANSFER.csv.

## Efeitos de ligar PMRF: H, com M1 ligada

Δexcesso=(MSC−média nula)ambas−(MSC−média nula)M1apenas.
IC95% bootstrap pareado5000das12sementes, condicional ao cenário;
intervalos descritivos não corrigidos globalmente.

| Perfil | Interferência | Módulo da soma | Soma dos módulos unitários |
|---|---|---|---|
| V4 | 0.10271 [0.09485, 0.11021] | -0.00293 [-0.00591, 0.00002] | 0.47115 [0.45219, 0.49063] |
| c216 | 0.15579 [0.14160, 0.17018] | 0.00049 [-0.00225, 0.00364] | 0.56171 [0.55047, 0.57351] |
| MyoGen72 | 0.02706 [0.01925, 0.03488] | 0.00103 [-0.00277, 0.00480] | 0.10993 [0.09293, 0.12686] |

Contraste pareado entre os efeitos na soma dos módulos e no módulo da soma:

| Perfil | Diferença de Δexcesso [IC95%] |
|---|---|
| V4 | 0.47408 [0.45371, 0.49492] |
| c216 | 0.56122 [0.55000, 0.57306] |
| MyoGen72 | 0.10890 [0.09033, 0.12668] |

Todos esses três contrastes são positivos com IC fora de zero. O ganho de
observabilidade se mantém nas mesmas sementes/fontes; não resulta de refit
neuronal ou de usar apenas a média positiva dos sinais retificados, pois
a média foi retirada em cada época antes do cálculo espectral.
Coerência é associação linear normalizada, não proporção de informação.

## Redução de amplitude pela soma assinada

Índice operacional `C_amp=1−mean(|Σu|)/mean(Σ|u|)`, em4–114s. Pela desigualdade
triangular, fica entre0e1, salvo arredondamento. Médias das12sementes, ambas:

| Banco | V4 | c216 | MyoGen72 |
|---|---:|---:|---:|
| H | 0.7829 | 0.7830 | 0.7800 |
| C | 0.8246 | 0.8240 | 0.7945 |
| W | 0.7812 | 0.7807 | 0.7547 |

H tem índice próximo0,78 nos três perfis, embora as magnitudes de coerência
difiram bastante. Isso ilustra por que um índice escalar de amplitude não
explica sozinho observabilidade de cada banda/fonte. Não significa78% de
informação perdida. O gráfico de sinais usa normalização própria por banco,
declarada na figura; não representa amplitude humana medida.

## Controle estatístico e resultados desfavoráveis

Mesmo Fourier parcial do benchmark: M115–30Hz, PMRF5–10Hz, condicionado na
outra fonte,110épocasHann1s semoverlap; mesmos1024nulos já salvos por fonte,
512treino/512validação. M1fases espectrais e PMRFgerativo têm hipóteses distintas.
Fontes/bandas/amplitudes também diferem, portanto a comparaçãoM1/PMRF não
isola identidade anatômica. Não gerar novos nulos nem ajustar limiares.

Esta família inclui3perfis×2fontes×4observações(CST/raw/rect_sum/sum_rect)=24.
P=(1+contagem_treino>=observado)/513; resolução corrigida mínima24/513≈0,0468.
BancoH é principal; C/W são controles em famílias separadas, fixadas antes
dos resultados. As864 estatísticas/pnominais anteriores deCST/rawH/rectH
foram reproduzidas;Holm24 é uma família diferente doHolm18 anterior.
Não atribuir diferenças de correção a novos disparos.

| Banco | Rejeições corrigidas com fonte ausente | FWERoff condicional entre sementes | FPRnominal por célula |
|---|---:|---:|---:|
| H | 1/576 | 2.54–6.25% | 1.56–11.13% |
| C | 3/576 | 1.56–4.10% | 1.56–11.13% |
| W | 2/576 | 2.54–5.86% | 1.17–11.13% |

Casos corrigidos de ausência:

| Banco | Perfil | Semente | Condição | Referência | Observação | pHolm24 |
|---|---|---:|---|---|---|---:|
| H | MyoGen72 | 77 | off | M1 | CST | 0.04678 |
| C | MyoGen72 | 77 | off | M1 | CST | 0.04678 |
| C | MyoGen72 | 77 | off | M1 | raw | 0.04678 |
| C | MyoGen72 | 77 | off | M1 | sum_rect | 0.04678 |
| W | V4 | 77 | off | M1 | sum_rect | 0.04678 |
| W | MyoGen72 | 77 | off | M1 | CST | 0.04678 |

CST é a mesma série repetida entre bancos; as linhas repetidas não são novas
falhas independentes. Todos os casos corrigidos desta etapa sãoM1/off;
não houve rejeição corrigida PMRF ausente nesta amostra de registros.
Isso não prova FPRzero. As células/sorteios nulos e bancos são dependentes.

A união das decisões das três famílias teve FWERoff condicional
5.66–9.96%, sem garantia nominal5%.
Não alegar correção global das três famílias; este valor foi calculado e
preservado explicitamente. Há desvios na calibração nominal, e Holm não
substitui a validade dos nulos marginais. Os controles sustentam uma leitura
condicional/descritiva do cenário, não garantia universal de taxas de erro.

## Conclusão científica e fechamento do diagnóstico

O diagnóstico localiza uma dependência da observação: misturar potenciais e
retificar o agregado não é intercambiável com retificar fontes separadas.
O acordo entre V4/c216/MyoGen72 persiste com a mesma atividade neural e com
formas/pesos controlados. Isso sustenta o estudo mecanístico de observabilidade
para o artigo. Não demonstra desaparecimento de toda informação PMRF, uma
vantagem fisiológica global de um modelo ou identificação de vias humanas.

Heterogeneidade e pesos influenciam a magnitude, sobretudo da interferência,
mas não são necessários para a falta de recuperação consistente no módulo
do agregado nesse ponto de entrada, banda e método. Regularidade dos disparos,
frequência/gain das fontes, filtros e estado continuam limitando generalização.
O observador é V4 comum, não o gerador nativo de EMG MyoGen.

Esta etapa curta está fechada: não exige novo ajuste neural. Os resultados
podem ser organizados no artigo com os limites e controles negativos.
Se o artigo incluirHP250, é preciso um protocolo de observação com banda
adequada; oLP180 desta etapa não testa isso. Isso pode usar os mesmos rasters,
sem que seja condição para aceitar este resultado delimitado. CalibraçãoMVC
continua um ramo separado de força/recrutamento com avaliação independente.
Força experimental e HOLDglobal permanecem; nenhuma nova busca, coleta,
calibração ou publicação externa foi iniciada.

## Integridade e reprodução

3567 entradas congeladas verificadas; master57/baseline/
c216 e resultados humanos intactos. 432checagens
de amplitude/triângulo; erroL2rel máximo ao reconstruirEMGoriginal
1.02e-13;48paridades de potencial comum
antigas. Adição direta de kernels em todos osspikes de72MUs/c21665both,
semFFT, conferiu as cinco séries derivadas com errorelativo abaixo1e−10.
576MSCs,3456correçõesHolm e
144efeitos foram conferidos independentemente.
864estatísticas nominais anteriores reproduzidas; nenhum novo raster.

`SIGNAL_INDEX.json`/`CANCELLATION.csv`: proveniência e índices de amplitude.
`TRANSFER.csv`/`NULL_CALIBRATION.csv`/`NULL_FAMILY_CALIBRATION.csv` e
`SUMMARY.json`: inferência completa. `KEY_RESULTS.json`: resumo compacto.
Figuras01–04 inspecionadas localmente; `REFERENCES.md` organiza fontes.
Reprodução: `reproduce_emg_observer_diagnostic.ps1 -ReplayOnly`, auditando
as séries e reproduzindo exatamente trêsCSVs de inferência e umJSON.
`OUTPUT_MANIFEST.json` sela a entrega; `RUNTIME.json` registra o ambiente.
