# BrainEMG 1.0.0 · Guia do notebook

O notebook permite acompanhar o caminho da modulação descendente até os disparos e os sinais de superfície. Você pode mudar as entradas, reanalisar uma gravação e salvar os resultados. Todos os sinais são sintéticos.

## Google Colab

[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/osmar235/SIMULATOR_BRAIN_MUSCLE/blob/v1.0.0/notebooks/BrainEMG.ipynb)

1. [Abra o BrainEMG no Colab](https://colab.research.google.com/github/osmar235/SIMULATOR_BRAIN_MUSCLE/blob/v1.0.0/notebooks/BrainEMG.ipynb) em uma sessão nova com CPU. Escolha **Ambiente de execução → Executar tudo**. Deixe **UPLOAD_IN_COLAB** desmarcado. A primeira célula baixa o instalador 1.0.0, confere o SHA-256 e verifica a instalação.
2. Aguarde **BrainEMG 1.0.0 | PASS**. Vá até **Experiment** para explorar a gravação de 24 s. Ajuste os parâmetros, clique em **Run / update** e salve com **Export ZIP**.
3. Se a rede bloquear o GitHub, use o [kit do notebook](https://github.com/osmar235/SIMULATOR_BRAIN_MUSCLE/releases/download/v1.0.0/BrainEMG_Notebook_1.0.0.zip) ou o [instalador .whl](https://github.com/osmar235/SIMULATOR_BRAIN_MUSCLE/releases/download/v1.0.0/brain_emg_research-1.0.0-py3-none-any.whl). Marque **UPLOAD_IN_COLAB** na primeira célula, execute tudo e selecione um arquivo. O ZIP do código-fonte não contém o instalador. Se uma biblioteca em uso mudar, reinicie a sessão e execute tudo novamente.

## Jupyter local

Para seguir o roteiro abaixo, baixe e extraia o [kit do notebook](https://github.com/osmar235/SIMULATOR_BRAIN_MUSCLE/releases/download/v1.0.0/BrainEMG_Notebook_1.0.0.zip).

Na pasta extraída, abra o PowerShell e use Python 3.14 para criar um ambiente novo. Os comandos abaixo instalam o Jupyter e as dependências. O notebook instala o simulador do próprio kit ao executar a primeira célula.

```powershell
py -3.14 -m venv .venv
.\.venv\Scripts\python.exe -m pip install jupyterlab "ipywidgets>=8,<9"
.\.venv\Scripts\python.exe -m jupyterlab BrainEMG.ipynb
```

Escolha o kernel Python desse ambiente e execute todas as células. A primeira execução inclui a compilação das funções do Numba. Se a interface não aparecer, use **Manual experiment** e troque `manual_run` para `True`. Para salvar nesse modo, use `save_zip = True`. O modo manual mantém seus próprios parâmetros.

## Entenda o painel

| Controle | Efeito |
|---|---|
| Profile | Seleciona baseline ou c216 no nível nativo ou no nível usado nas comparações controladas. |
| Drive | Define o que chega aos músculos. M1 e PMRF podem atuar juntos ou separados. Neither remove a modulação compartilhada. Os tons substituem o comando e a contribuição limpa do EEG. |
| Seed | Seleciona uma realização. Mantenha a semente para estudar uma alteração isolada. |
| Recording | Escolhe 24 ou 120 segundos. Mudar a duração também muda a realização dos processos de ruído. |
| Input band e Change | Ajustam a amplitude da banda selecionada no comando compartilhado e na projeção limpa do EEG. O fundo do EEG é adicionado depois. Use 0% para manter a amplitude original. |
| EEG noise × | Multiplica a amplitude do fundo do EEG. Não é uma escala em decibéis. |
| Scoring band | Seleciona os bins de 5–12, 13–29 ou 30–49 Hz. Esse controle só muda a análise. |
| Window | Seleciona 4,5, 9, 18, 48 ou 108 s a partir do segundo 5. As duas janelas maiores requerem a gravação de 120 s. |
| Start e Rectify both EMG traces | Mostram outro trecho de um segundo ou os EMGs retificados. O EEG continua com sinal. Esses dois controles não recalculam a tabela. |

Use **Run / update** após escolher parâmetros ou uma predefinição. Se apenas a banda de análise ou a janela mudar, o programa reutiliza a gravação. O botão de exportação fica desativado enquanto há mudanças pendentes.

## Três verificações rápidas

- Com **Quick preset**, confira a coerência de Fourier em beta. A linha EEG–EMG passa de aproximadamente 0,1381 para 0,0551 com retificação. EMG–EMG passa de 0,2805 para 0,0508. Esses números são uma verificação da semente 65.
- Aumente apenas o fundo do EEG para 2. Os sinais de EMG e as medidas entre os EMGs devem permanecer iguais. O par EEG–EMG pode mudar.
- Selecione **120 s preset**, execute e exporte. Reduza a entrada em beta em 5%, repita e compare as duas tabelas. A fração de área usa os limiares empíricos do estudo. Um traço indica ausência de calibração compatível. Não representa zero.

## O que vem na exportação

Ao clicar em **Export ZIP**, o Colab cria um arquivo na sessão e solicita o download. Confira a pasta Downloads do computador. Se o navegador bloquear a transferência, abra a barra lateral **Arquivos** do Colab, atualize a lista e baixe o ZIP pelo nome mostrado abaixo do botão. Não é necessário conceder permissão para downloads automáticos. O aviso anterior desaparece quando os parâmetros mudam. Os arquivos anteriores continuam na sessão até o ambiente ser descartado.

| Arquivo | Conteúdo |
|---|---|
| `traces.png` e `results.png` | Trecho mostrado e comparação dos dois pares. |
| `signals.npz` | Registro completo, fontes internas, disparos, sinais de superfície e parâmetros. |
| `settings.json` | Configuração, janela, versões e identificação da instalação. |
| `channels.csv` | Tempo em segundos e cinco canais sintéticos a 500 Hz. |
| `spectra.csv` | Coerência de Fourier de 5 a 49 Hz para cada par e representação. |
| `scores.csv` | Médias de Fourier e Morlet, área e fração de área. Na tabela do painel a fração aparece em porcentagem. |

Para reabrir o registro, extraia o resultado e use `rec = sim.load_recording("signals.npz")` na pasta correspondente. As escalas verticais da figura são independentes. M1, PMRF, comando e disparos são referências internas. Os sinais de superfície não identificam uma via neural isoladamente. Uma única realização não permite recomendar o melhor método. Força e MVC permanecem experimentais.
