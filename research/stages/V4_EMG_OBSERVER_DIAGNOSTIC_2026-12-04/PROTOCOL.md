# Diagnóstico do observador EMG — 04/12/2026

Usar somente os144rasters já salvos do benchmark pareado V4/c216/MyoGen72,
12sementes e4condições off/M1/PMRF/ambas,120s+1spre. Nenhuma nova simulação
neural, fonte, ajuste, seed ou dado humano. Preservar fontes, parâmetros,
baseline, perfil c216 fisiológico e o ramo de entrada externa do benchmark.
O ponto~28Hz/recrutamento72 é sintético; não é MVC humana nem a configuração
c216 original de entrada2.4. Este é um diagnóstico fechado de observação.

## Transformações fixadas antes dos resultados

Cada unidade: convolução do raster5kHz com seu potencial, LP180HzButterworth4
zero-phase5kHz, retirar1spre, resample_poly1/5, BP5–180HzButterworth4sosfiltfilt.
Mesmos filtros/ordem temporal do observador anterior. Toda retificação ocorre
depois desses filtros, sem novo filtro de envelope. Epochs de1s retiram a
média, inclusive oDCpositivo dos sinais retificados.

Três bancos, escolhidos sem olhar coerência:
H=potenciais originais20mm_disk5 do bancoA;
C=potencialMU00 idêntico em forma e amplitude para todas as72unidades;
W=formaMU00 comum, multiplicada por ||k_i||2/||k_00||2, preservando a energia
L2 do potencial original de cada unidade em5kHz. C altera forma e pesos;
W preserva esses pesos energéticos, não todos os atributos da morfologia.
São controles matemáticos, não novos modelos fisiológicos de EMG.

Para cada banco, comparar:
1. raw=sum_i u_i (interferência assinada);
2. rect_sum=abs(sum_i u_i) (retificação experimental do agregado);
3. sum_rect=sum_i abs(u_i) (soma dos módulos de fontes unitárias separadas,
   controle diagnóstico não observável diretamente em uma única derivaçãoEMG).
CST original é referência adicional, idêntica nos três bancos.

Não retificar o kernel ou cada spike isolado para aproximar sum_rect.
Calcular a onda completa de cada unidade antes do módulo, preservando
sobreposição, filtros e bordas. Usar os registros completos para filtrar,
analisando apenas4–114s/110s. Sem novas janelas, HP250 ou wavelet.

Índice operacional C_amp=1−mean(abs(sum_i u_i))/mean(sum_i abs(u_i)), em4–114s.
Triângulo garante0≤C_amp≤1 (tolerância numérica). Isso quantifica redução de
amplitude por soma assinada; não mede fração de informação neural perdida.
Calcular RMS/médias e o índice por banco/perfil/semente/condição.

## Paridade e auditoria

O rawH salvo anteriormente permanece canônico para reproduzir suas estatísticas.
Exigir soma das unidades filtradas concordante com esse raw: erroL2rel≤1e−10,
erro máximo≤1e−8*maxabs(raw). Para C, comparar também aos antigos arquivos
emg_single_kernel quando disponíveis. Não ajustar tolerância pelo resultado.
Checar desigualdade triangular em todas amostras e bancos. Auditoria separada
por adição direta de kernels nas posições dos spikes, semFFT, para todas72MUs
de c21665both; comparar as cinco séries derivadas às obtidas viaFFT.

## Testes e contrastes

Mesmo método do benchmark: Fourier parcial condicionado na outra fonte,
M115–30Hz, PMRF5–10Hz,110janelasHann1s semoverlap, sem renormalizar/alterar
fontes. Reutilizar os1024nulos por fonte já salvos:512treino/512validação;
M1fases espectrais por semente e PMRFgerativo histórico. Não gerar novas fontes.

P=(1+contagem_treino>=observado)/513, alpha0.05.
Holm24 por banco/semente/condição:3perfis×2fontes×4observações (CST/raw/
rect_sum/sum_rect). O menor p corrigido possível é24/513≈0.0468.
BancoH/ambas é principal. C é controle de potencial idêntico e W sensibilidade
de forma/pesos, famílias separadas predefinidas; não alegar FWERglobal5% sobre
os três bancos ou quatro condições. Não usarHolm72 com esta resolução, que
impossibilitaria qualquer primeira rejeição. Declarar a mudança da família18
anterior para24; rawH/rectH/CST e seus p nominais devem reproduzir o benchmark.

Reportar presentes/ausentes, nominal/corrigido, Δexcesso ao ligar cada fonte
com a outra ligada e desligada, ICbootstrap pareado5000das12sementes usando
os índices históricos. Contrastes predefinidos:sum_rect−rect_sum e raw−rect_sum
por banco; C−H e W−H por observação. ICdescritivos não corrigidos globalmente.
Excesso=MSC−média nula, não proporção linear de informação.

Negativos reais nas condições de fonte ausente e calibração condicional com
512referências reservadas. Calcular FWERoff por banco e união das decisões das
três famílias separadas; essa união não tem garantia nominal5%. Conservar
desvios de calibração, incluindo a limitação dos nulos nominais do benchmark.
Não modificar testes para remover falsos positivos ou obter recuperação.

## Critérios de interpretação

Recuperação emsum_rect mas não emrect_sum, com disparos intactos, localiza
dependência na operação de mistura/retificação sob este cenário. Não identifica
uma via humana nem prova perda física de informação. Persistência emC/W testa
se heterogeneidade de potenciais/pesos é necessária para esse comportamento;
discordância não autoriza inferir um único mecanismo sem outros controles.
Não decidir vencedor fisiológico por coerência, índiceC_amp ou número de hits.
Força experimental, HOLDglobal e análises humanas anteriores permanecem.
Entregar figuras, relatório, hashes, auditoria e reprodução local sem regravar
originais. Não contatar autores, publicar ou baixar dados novos.
