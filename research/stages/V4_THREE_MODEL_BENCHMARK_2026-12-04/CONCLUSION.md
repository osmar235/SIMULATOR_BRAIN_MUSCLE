# Benchmark M1/PMRF→EMG: duas arquiteturas, três perfis

04/12/2026. Execução no computador do pesquisador, sem dados humanos ou fit
fisiológico. Baseline, master57, seleção c216 e registros anteriores preservados.
144 combinações de120s:96 novas e48 verificadas/reutilizadas.

**O controle de recrutamento/taxa foi atingido na análise principal.
Diferença máxima entre taxas médias: 0.66%.
Nenhum dos três perfis recuperou PMRF no retificado na janela principal, embora a recuperação nos disparos/interferência deva ser lida na tabela. Esse acordo é específico do ponto controlado e não demonstra ausência de transmissão descendente.**

## O que foi comparado

V4 original, perfil c216 e ramo descendente/motoneurônios de MyoGen72,
commit825ef3a. São duas arquiteturas com três perfis, não três modelos
independentes. Todas as saídas EMG usam o mesmo banco físico V4. Não é uma
comparação dos geradores nativos de EMG dos dois pacotes ou de sua validade global.

Constantes intrínsecas, ruído, limiares e adaptação de cada perfil foram
preservados. O controle altera o nível médio de entrada externa e, por manter
o ganho fracionárioEPS, sua modulação absoluta. Não confundir C216/DC com a
configuração completa c216 usada nas avaliações humanas, que tinha DC2.4.
O arquivo congelado nunca foi editado. Não são níveis calibrados de MVC humana.

Níveis externos:V4=3.92726836294;C216=4.09944720217;
MyoGenDD=380.0Hz. V4/MyoGen eram pontos já selecionados;
o novoDCc216 usou15ensaios tônicos30s em sementes801/802/803, somente taxa/
recrutamento, antes de resultados de coerência. Taxa calibrada c216
28.240Hz para alvo28.077Hz.
Não houve ajuste por resultado em nenhuma das12sementes de avaliação históricas.

## Recrutamento, taxas e diferença residual

Médias entre12sementes, condição ambas, janela4–114s:

| Perfil | Taxa no ponto originalHz | Ativas originais | Taxa no controleHz | Ativas controle | MedianaCV no controle | P10–P90 das taxasHz |
|---|---:|---:|---:|---:|---:|---:|
| V4 original/DC | 7.759 | 72.0 | 28.279 | 72.0 | 0.0594 | 25.36–31.05 |
| C216/DC externo | 11.014 | 72.0 | 28.197 | 72.0 | 0.0486 | 26.21–30.53 |
| MyoGen72/DD | 14.074 | 61.0 | 28.093 | 72.0 | 0.1098 | 22.52–30.51 |

O critério de diferença de médias≤5% e recrutamento médio≥71 foi
satisfeito nas quatro condições.
A taxa é contagem/110s de todo o pool72, incluindo unidades silenciosas.
CV usa ISIs com pelo menos5intervalos. Estas métricas de estado não são os
resumos por quantis usados nas comparações humanas.
Distribuições de taxa, CV, convergência e ruído relativo não foram igualados.
Parear média e recrutamento não isola todas as diferenças dos motoneurônios.

## Recuperação principal das fontes

Fontes juntas,110s analisados; número de sementes com p≤0.05 apósHolm18:

| Fonte | Observação | V4 original/DC | C216/DC externo | MyoGen72/DD |
|---|---|---:|---:|---:|
| M1 | Disparos agregados | 12/12 | 12/12 | 12/12 |
| M1 | Interferência5–180Hz | 12/12 | 12/12 | 12/12 |
| M1 | Retificado | 12/12 | 11/12 | 11/12 |
| PMRF | Disparos agregados | 12/12 | 12/12 | 12/12 |
| PMRF | Interferência5–180Hz | 12/12 | 12/12 | 10/12 |
| PMRF | Retificado | 0/12 | 0/12 | 0/12 |

Referências são as projeções descendentes simuladas, não EEG de escalpo.
Coerência parcial de Fourier condicionada na outra fonte:15–30HzM1 e5–10HzPMRF,
1sHann semoverlap, média por banda. Mesma modulaçãoq(t), ganhoPMRF0.5 e
EPSfracionário nos perfis. V4 converte em corrente/LIF, MyoGen em frequência
do geradorDD e dinâmica sináptica; não são correntes efetivas iguais.
Fontes independentes/estacionárias são hipóteses da simulação e dos nulos.

Off significa ausência de modulação descendente, mantendo nível tônico e ruído.
Mesma realização OU em todas condições por perfil/sementeV4; mesmo seed_scope
no MyoGen, sem afirmar ruído sináptico idêntico ponto a ponto entre arquiteturas.
MyoGen72 não herda a calibraçãoMVC humana do perfil completo.

## Efeito de ligar cada fonte e contrastes entre perfis

Δexcesso=(MSC−média nula)both−(MSC−média nula)outra_fonte_apenas.
IC95% bootstrap pareado5000das12sementes, condicional ao cenário, sem
ajuste global dos intervalos. Coerência/excesso não é fração de informação
neural preservada; valor negativo não demonstra inibição física.

| Fonte | Observação | Perfil | Δexcesso [IC95%] | Detecções com fonte ausente/12 |
|---|---|---|---|---:|
| M1 | Disparos agregados | V4 original/DC | 0.55799 [0.55016, 0.56608] | 0/12 |
| M1 | Disparos agregados | C216/DC externo | 0.61702 [0.61008, 0.62349] | 0/12 |
| M1 | Disparos agregados | MyoGen72/DD | 0.37275 [0.36814, 0.37788] | 0/12 |
| M1 | Interferência5–180Hz | V4 original/DC | 0.30385 [0.29855, 0.31013] | 0/12 |
| M1 | Interferência5–180Hz | C216/DC externo | 0.36993 [0.36546, 0.37383] | 0/12 |
| M1 | Interferência5–180Hz | MyoGen72/DD | 0.11393 [0.10589, 0.12182] | 0/12 |
| M1 | Retificado | V4 original/DC | 0.01946 [0.01682, 0.02225] | 0/12 |
| M1 | Retificado | C216/DC externo | 0.01967 [0.01535, 0.02401] | 0/12 |
| M1 | Retificado | MyoGen72/DD | 0.01551 [0.01219, 0.01911] | 0/12 |
| PMRF | Disparos agregados | V4 original/DC | 0.55341 [0.54052, 0.56599] | 0/12 |
| PMRF | Disparos agregados | C216/DC externo | 0.64484 [0.63528, 0.65524] | 0/12 |
| PMRF | Disparos agregados | MyoGen72/DD | 0.12587 [0.10906, 0.14319] | 0/12 |
| PMRF | Interferência5–180Hz | V4 original/DC | 0.10271 [0.09485, 0.11021] | 0/12 |
| PMRF | Interferência5–180Hz | C216/DC externo | 0.15579 [0.14160, 0.17018] | 0/12 |
| PMRF | Interferência5–180Hz | MyoGen72/DD | 0.02706 [0.01925, 0.03488] | 0/12 |
| PMRF | Retificado | V4 original/DC | -0.00293 [-0.00591, 0.00002] | 0/12 |
| PMRF | Retificado | C216/DC externo | 0.00049 [-0.00225, 0.00364] | 0/12 |
| PMRF | Retificado | MyoGen72/DD | 0.00103 [-0.00277, 0.00480] | 0/12 |

Diferença desses efeitos, com pareamento de sementes:

| Contraste | Fonte | Observação | Diferença [IC95%] |
|---|---|---|---|
| c216−V4 | M1 | Disparos agregados | 0.05903 [0.04912, 0.06887] |
| c216−V4 | M1 | Interferência5–180Hz | 0.06608 [0.06064, 0.07141] |
| c216−V4 | M1 | Retificado | 0.00021 [-0.00562, 0.00579] |
| c216−V4 | PMRF | Disparos agregados | 0.09143 [0.07793, 0.10533] |
| c216−V4 | PMRF | Interferência5–180Hz | 0.05308 [0.03743, 0.06655] |
| c216−V4 | PMRF | Retificado | 0.00342 [-0.00067, 0.00798] |
| V4−MyoGen72 | M1 | Disparos agregados | 0.18524 [0.17747, 0.19399] |
| V4−MyoGen72 | M1 | Interferência5–180Hz | 0.18992 [0.18219, 0.19700] |
| V4−MyoGen72 | M1 | Retificado | 0.00395 [-0.00035, 0.00826] |
| V4−MyoGen72 | PMRF | Disparos agregados | 0.42754 [0.41024, 0.44602] |
| V4−MyoGen72 | PMRF | Interferência5–180Hz | 0.07565 [0.06638, 0.08571] |
| V4−MyoGen72 | PMRF | Retificado | -0.00396 [-0.00920, 0.00118] |
| c216−MyoGen72 | M1 | Disparos agregados | 0.24427 [0.23570, 0.25237] |
| c216−MyoGen72 | M1 | Interferência5–180Hz | 0.25600 [0.24770, 0.26452] |
| c216−MyoGen72 | M1 | Retificado | 0.00416 [-0.00057, 0.00858] |
| c216−MyoGen72 | PMRF | Disparos agregados | 0.51898 [0.50210, 0.53559] |
| c216−MyoGen72 | PMRF | Interferência5–180Hz | 0.12872 [0.11310, 0.14481] |
| c216−MyoGen72 | PMRF | Retificado | -0.00054 [-0.00548, 0.00395] |

Um intervalo que inclui zero não prova equivalência. Um intervalo que não
inclui zero é diferença dentro do cenário, não superioridade fisiológica.
Não atribuir resíduos apenas a uma constante ou a um mecanismo: o ruído,
limiares, distribuição de taxas, convergência e composição dos disparos
permanecem distintos, mesmo com o observadorEMG comum.

## Duração e falsos positivos

PMRF comM1ligada; janelas aninhadas do mesmo registro120s:

| Tempo analisados | Perfil | Disparos | Interferência | Retificado |
|---|---|---:|---:|---:|
| 20 | V4 original/DC | 12/12 | 8/12 | 0/12 |
| 20 | C216/DC externo | 12/12 | 11/12 | 0/12 |
| 20 | MyoGen72/DD | 10/12 | 1/12 | 1/12 |
| 50 | V4 original/DC | 12/12 | 12/12 | 0/12 |
| 50 | C216/DC externo | 12/12 | 12/12 | 0/12 |
| 50 | MyoGen72/DD | 12/12 | 4/12 | 0/12 |
| 110 | V4 original/DC | 12/12 | 12/12 | 0/12 |
| 110 | C216/DC externo | 12/12 | 12/12 | 0/12 |
| 110 | MyoGen72/DD | 12/12 | 10/12 | 0/12 |

Não são ensaios nativos30/60s nem estimativas de duração mínima universal.
Nenhum HP250 ou wavelet foi calculado. A banda físicaLP180Hz não suporta
testar HP250 nesse caminho; filtro inferior5Hz preservado na observação padrão.

No principal110s, os controles de intervenção ausente tiveram1
rejeições corrigidas em432testes correlacionados (20 nominais).
Casos corrigidos: semente77, MyoGen72, condiçãooff, referênciaM1, observaçãoCST, pHolm18=0.03509.
Cada fonte esteve ausente emoff e na condição com apenas a outra fonte.
O total não é uma amostra de testes independentes nem uma taxa populacional.
FWER condicional de validaçãooff: 1.95–5.08%
entre12registros, com512referências de validação por registro e intervalos
binomiais emNULL_FAMILY_CALIBRATION.csv. Taxas nominais condicionais por
célula variaram1.56–11.13%;30células
tiveram limite inferior doIC95% acima5%. Não ocultar essas discrepâncias
nem anunciar FPRzero/universal ou garantia de5% em todas as hipóteses.

NulosM1 por fases espectrais, PMRFgerativo histórico,512treino/512validação,
iguais entre perfis/readouts. P=(1+contagem_treino>=observado)/513.
Família18 por semente/condição/janela,3perfis×2fontes×3observações.
As sensibilidades/controles são famílias separadas, não ajuste global sobre
todas as durações e condições. Nulos compartilhados não são pessoas ou
milhares de novos experimentos independentes.

## O que acrescenta ao simulador e ao artigo

1. Se a fonte é recuperada no CST mas falha no retificado, isso delimita a
   observabilidade dessa fonte no processamento, não sua ausência no gerador.
2. Concordância entre perfis em um ponto controlado é evidência de robustez
   interna à configuração, não comprovação de anatomia humana. Divergências
   apontam dependência da arquitetura/estado/observação e devem ser publicadas.
3. A melhora humana de taxa/CV de c216 e este teste no novoDC respondem
   perguntas diferentes. Não retirar o resultado humano nem atribuir ao
   perfil fisiológico original as detecções obtidas sob outra entrada.
4. Não extrapolar o ponto de recrutamento completo~28Hz para todas as tarefas
   ou níveisMVC. Para discutir mínimos de coleta ou outros filtros/métodos,
   é necessário outro protocolo dentro de banda e hipóteses adequadas.

Próxima ação útil: organizar estes contrastes no artigo com a síntese humana
separada e definir uma análise direcionada do observador/duração somente onde
este resultado mostrar uma questão aberta. Não iniciar novo fit aos mesmos
dados humanos para fazer os perfis concordarem.
Força segue experimental; HOLD fisiológico global e baseline preservados.

## Integridade, portabilidade e reprodução

A ancoragemMyoGen65both reproduziu exatamente disparos,72trens nativos,
entrada e EMG. ParidadesV4/c216 nos pontos congelados eV4pareado passaram;
reexecuçãoC21665both do controle também exata.
Uma reconstruçãoPMRF com arredondamento diferente entre ambientes foi
detectada antes do novo ensaio. Os12comandos4condições foram então
materializados uma vez no ambienteV4 e lidos bit a bit pelos dois ambientes.
VerINPUT_PORTABILITY_AMENDMENT.json, código/registro inicial preservados.

3201 entradas congeladas conferidas; master57,
baseline,c216 e resultados humanos intocados. Checagens independentes:
10368taxas,10368CVs,
3456trens nativos→grade (erro máximo
0.10000480ms),144MSCs,
2592correçõesHolm e108
resumos de efeito. Os144MSC/pPMRF históricos dos ramosV4/MyoGenM1/ambas
foram reproduzidos; a correção agoraHolm18 pode mudar detecções em relação
aoHolm12 antigo, sem mudança dos sinais.

Execução limitada por memória e registrada emRESOURCES.json. Filas suplementares
antecipam somente tarefas já previstas; não criam novas células de desenho.
Nenhum dado humano, reservaP7–P12, TA ou antigaADM/FDI foi analisado.
Reprodução exata das seis tabelas e doisJSONs: `reproduce_three_model_benchmark.ps1 -ReplayOnly`.
Figuras01–05, fontes emREFERENCES.md; hashes finais emOUTPUT_MANIFEST.json.
