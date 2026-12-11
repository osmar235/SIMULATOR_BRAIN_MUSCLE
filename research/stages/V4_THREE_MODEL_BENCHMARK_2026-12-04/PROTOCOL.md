# Benchmark M1/PMRF entre três perfis — 04/12/2026

Autorização direta: benchmark local com controles comuns de entrada,
recrutamento e taxas, preservando baseline e candidata congelada. Nenhum
dado humano, ajuste às bases avaliadas, atualização de dependências ou
publicação externa. Esta etapa é computacional, não validação cerebral humana.

## Comparação e limites de escopo

V4 original, perfil c216 e MyoGen72 (commit825ef3a já instalado).
Preservar equações, limiares, adaptação e ruído de cada perfil. MyoGen usa seu
ramo de entrada descendente e motoneurônios; EMG é gerado pelo observador
V4 comum, não pelo EMG nativo MyoGen. Não testar aqui todo o pacote MyoGen.

Os três pontos originais são preservados e usados como referência de taxas/
recrutamento, não como uma segunda família de novos testes de coerência.
O experimento principal é um ramo de entrada externa com taxa média e
recrutamento próximos. Não chamar esse ramo de configuração fisiológica
c216 intacta em todos os aspectos: seu nível médio de entrada é diferente.
O arquivo FROZEN_SELECTION original e seus parâmetros não serão alterados.

V4 e MyoGen reutilizam a seleção de operação anterior: externoV4=3.9272683629380705,
DDMyoGen=380Hz. Alvo tônico de calibração28.076851851851853Hz, quase todas72MUs.
Para c216, variar somente o nível médio externo, mantendo sigma0.2,tau5ms,
limiares p0.5 e h0. Sementes801/802/803,30s+1spre,comandoq=0,
estatísticas4–29s. Grade[2.4,3.5,4.25,5.25], até3 interpolações entre pontos
medidos. Escolher ponto mais próximo do alvo, exigindo≥71ativas em cada
semente e diferença de média≤1%. Se não alcançar, declarar falha e não
ajustar limiares/ruído. Não ler EMG/coerência para selecionar o ponto.
Congelar seleção antes de gerar/abrir os novos resultados espectrais.

## Entrada e execução

Mesmos12seed IDs65,68,69,70–78; registros120s+1spre, fontes históricas120s.
Quatro condições por perfil/semente:off,apenasM1,apenasPMRF,ambas.
q=M1+0.5PMRF, sem renormalizar soma/ablação. Mesmos q(t) e ganho fracionário
EPS=.05/2.0222794960174553. V4:DC+EPS*DC*q+OUprivado; MyoGen:DDHz*(1+EPS*q).
São entradas em unidades/dinâmicas distintas, não correntes efetivas idênticas.
A amplitude absoluta muda com DC e a razão ruído/drive também muda.
Sem alterar fonte PMRF/Euler1ms ou seu ganho. Sem usar coerência para parear.

144 combinações principais=3perfis×12sementes×4condições; reutilizar48
rasters pareados antigosV4/MyoGen emM1/ambas. Gerar96 novos:24V4off/PMRF,
48c216 com novoDC e24MyoGenoff/PMRF. Reutilizar apenas arquivos com hashes
verificados. Natural36both usados somente para referência do estado.
Mesmo OU realizado em todas condições do mesmo perfil/semente V4; emMyoGen
usar o mesmo seed_scope nas condições, sem supor igualdade ponto a ponto
do ruído sináptico interno entre arquiteturas. Não chamar sementes de pessoas.

Paridade antes da avaliação: aceleradorV4/c216 no ponto congelado deve
reproduzir rasters/EMG anteriores; V4 no ponto pareado deve reproduzir arquivo
anterior. Reexecutar MyoGen65both pareado, exigindo spikes, tempos nativos,
drive e EMG idênticos ao arquivo histórico. Registros originais não regravados.
Checar quantização dos tempos nativos para5kHz em todos os novosMyoGen.

## Observação e análise comuns

72MUs, bancoA/20mm_disk5 comum,LP180Hz antes de saída1kHz. BP5–180HzN4
zero-phase; interferência e módulo posterior. CSTbinned1ms. Não HP250 nem
wavelet neste bloco. Referências são projeções descendentes simuladas,
não EEG de escalpo. Separar entrada, disparos agregados e observação de EMG.

Coerência parcial de Fourier, condicionada na outra fonte: M1 15–30Hz,
PMRF5–10Hz. JanelasHann1s, sem overlap, média removida por segmento.
Principal4–114s(110épocas); sensibilidades4–24s/4–54s(20/50épocas) do mesmo
registro120s. Não equivalem a registros nativos30/60s ou ensaios independentes.
Nulos comuns já congelados:512treino+512validação. M1 fases espectrais
independentes por semente; PMRF gerativoEuler conhecido. Modelos nulos
diferentes por fonte, mesmos sorteios por perfil/readout. Hipóteses de
estacionariedade e independência são limitações, não fatos humanos demonstrados.

P=(1+contagem_treino>=observado)/513. Holm18 por semente/condição/janela,
3perfis×2fontes×3observações; família principal ambas/110s. As outras condições
e durações são controles/sensibilidades com famílias separadas, não controle
global de todas as perguntas. Resolução mínima permite18/513<0.05.
Excesso=MSC−média nula. Reportar nominal/corrigido, efeitos de fonte ligada
com outra ligada(both−pmrf/M1, both−m1/PMRF) e outra desligada, e ICbootstrap
pareado5000das12sementes usando os índices históricos. ICdescritivos não
ajustados globalmente; coerência não é proporção linear de informação transmitida.

Validar ausência real de cada fonte e FWER condicional dos512nulos de validação
no contextooff, preservando dependência entreperfís/readouts. Não tratar
sorteios nulos/células como participantes ou garantia de erro universal5%.
Recrutamento/FR em4–114s: pool72 incluindo silenciosas,ativas≥1Hz; mostrar
distribuição e ISI-CV. Na avaliação exigir diferença máxima entre médias dos
três perfis≤5% e todas as médias de recrutamento≥71, sem reajuste posterior.
Se falhar, reportar; não forçar equivalência de distribuições/CV.

## Interpretação e integridade

Não atribuir resíduos exclusivamente às equações dos motoneurônios: ruído,
convergência, distribuição de taxas e entrada absoluta permanecem distintos.
Um resultado no ponto sintético~28Hz/recrutamento completo não vale para
todos os níveis, MVC humana, anatomiaM1/PMRF ou coerência humana.
Concordâncias e discordâncias são ambos resultados; sem vencedor fisiológico.
Congelar scripts/entradas, auditar paridade, métricas, falsos positivos e replay.
Atualizar relatórios/referências/figuras e preservar master57, baseline, c216,
avaliações humanas e política de exclusão ADM/FDI. Força continua experimental.
