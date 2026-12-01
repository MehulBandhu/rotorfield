from pathlib import Path
import json,html
import numpy as np,pandas as pd
from reportlab.platypus import SimpleDocTemplate,Paragraph,Table,TableStyle,Spacer,PageBreak,Image
from reportlab.lib.styles import getSampleStyleSheet
from reportlab.lib import colors
R=Path(__file__).resolve().parent;D=pd.read_csv(R/'all_scores.csv');S=pd.read_csv(R/'fresh_seed_mean.csv');C=pd.read_csv(R/'comparison_table.csv');A=json.loads((R/'training_audit.json').read_text());P=json.loads((R/'PLAN.json').read_text());styles=getSampleStyleSheet();styles['BodyText'].fontSize=9;styles['BodyText'].leading=12;styles['BodyText'].spaceAfter=7;story=[];web=[]
def p(t):story.append(Paragraph(html.escape(t),styles['BodyText']));web.append('<p>'+html.escape(t)+'</p>')
def title(t):story.append(Paragraph(html.escape(t),styles['Title']));web.append('<h1>'+html.escape(t)+'</h1>')
def head(t):story.append(Paragraph(html.escape(t),styles['Heading2']));web.append('<h2>'+html.escape(t)+'</h2>')
def page():story.append(PageBreak())
def image(n,w=510,h=None):
 from PIL import Image as PI
 path=R/'figures'/n;im=PI.open(path);story.append(Image(str(path),width=w,height=h or w*im.height/im.width));web.append('<img src="figures/'+n+'">')
def table(headers,rows,widths=None):
 t=Table([[Paragraph(html.escape(str(x)),styles['BodyText']) for x in r] for r in [headers]+rows],colWidths=widths or [511/len(headers)]*len(headers),repeatRows=1);t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#e5f0f0')),('GRID',(0,0),(-1,-1),.3,colors.HexColor('#c7d3d5')),('VALIGN',(0,0),(-1,-1),'TOP'),('TOPPADDING',(0,0),(-1,-1),4),('BOTTOMPADDING',(0,0),(-1,-1),4)]));story.extend([t,Spacer(1,8)]);web.append(pd.DataFrame(rows,columns=headers).to_html(index=False))
def rows(region,variant='canonical'):
 g=S[S.region.eq(region)&S.variant.eq(variant)].groupby('tile_km').mean(numeric_only=True);return g
title('Small checkerboard gaps: fitting and generalization');p('29 November 2026 | fresh neural-network training | GSI 200 m grid')
p('The previous network could not be classified confidently as overfit or underfit from its aggregate logs and the changed mask task. This new experiment directly compares exact training examples, geographic validation, new geographic test windows, and new checkerboard phases. It diagnoses this controlled checkerboard task, not the historical cause of every earlier navigation error.')
p('Both new runs show late overfitting on the fixed bank: after the selected checkpoints, training MSE falls another 64% and 81%, while validation MSE rises about 8% and 11%. The main results use the earlier best-validation checkpoints, not the most optimistic training fit. This does not retrospectively diagnose the original network.')
image('masks.png',h=130);p('Black cells are hidden. Each image shows a 6.4 km crop of the actual pattern; the model sees a 25.6 km window. Exactly half the pixels are hidden at each scale. The 200 m square is one grid cell; finer gaps cannot be tested on this grid.')
head('What was trained');p('Two new 1.49M-parameter U-Nets were initialized randomly, with seeds 711 and 712. Each saw the same 32 training windows under all four canonical masks: 128 exact examples, sampled repeatedly. No augmentation was used, deliberately, so testing on the training set means an exact input/target replay. Every hidden pixel contributes to loss. The original pretrained G network is a separate reference, not the initialization for either new model.')
head('Main geographically held-out result')
g=rows('test');table(['Square side','Mean RMS error, new nets','Mean skill vs visible mean'],[[f'{s*1000:.0f} m',f'{r.rmse_nt:.1f} nT',f'{r.skill:.3f}'] for s,r in g.iterrows()],[110,210,191])
p('Each row has 32 geographic windows and two initialization scores averaged within each window. Windows overlap and come from one survey. Skill equals 1 minus squared error relative to a visible-mean fill: one is perfect, zero matches that baseline. These are field reconstruction scores, not navigation errors in metres.')
page();title('Was the new training normal?');image('learning_curves.png',h=195)
table(['Setting','Exact choice'],[['Architecture','Same width-28, three-level U-Net as G; 1,490,581 parameters. Fresh random weights.'],['Data','32 fixed training, 16 validation and 32 geographically separate test windows, 128 x 128 cells each.'],['Input / target','Visible field plus missing-data mask; target is hidden true field. Known-only normalization.'],['Training','3,000 AdamW steps per seed, batch 16; 48,000 presentations of 128 fixed examples.'],['Optimizer','LR 0.001, 100-step warmup, cosine decay to 0.00005; weight decay 0.0001; clipping at 1.'],['Selection','Full fixed training and validation losses every 100 steps; select minimum validation loss. Test never chooses the checkpoint.'],['Variants','Evaluate both best-validation and final checkpoints; original G, Gaussian, linear and visible-mean references.']],[110,401])
p('This is a conventional finite-data supervised fitting experiment. The fixed bank and absence of augmentation are intentional diagnostic choices, not a claim of an optimal production training recipe. A different seed changes initialization and minibatch order, not the data split. Training presentation counts confirm that every exact training example was used.')
page();title('Training-area scores versus new geography');image('train_test.png',h=195)
rs=[]
for size in [.2,.4,.8,1.6]:
 out=[f'{size*1000:.0f} m']
 for region in ['train','val','test']:
  q=rows(region).loc[size];out.append(f'{q.rmse_nt:.1f} / {q.skill:.3f}')
 rs.append(out)
table(['Square side','Train RMS nT / skill','Validation RMS nT / skill','Test RMS nT / skill'],rs,[100,137,137,137])
p('At 200 m, raw test RMS can be lower than raw training RMS because regional field amplitudes differ. Fitting is assessed using fixed-loss trajectories and normalized scores, not one raw nT ratio.')
p('Scores average each seed within a window before averaging windows. Training scores reuse exact fitted inputs and are optimistic by design. Validation selected checkpoints; geographic test did not. Normalized MSE also remains available because nT error changes with local field amplitude. Neither raw nT nor normalized MSE alone makes different regional geology identical.')
head('Checkpoint evidence')
checkpoint_rows=[]
for seed,v in A.items():
 best_test=D[D.region.eq('test')&D.variant.eq('canonical')&D.method.eq(f'fresh_{seed}_best')].normalized_mse.mean();last_test=D[D.region.eq('test')&D.variant.eq('canonical')&D.method.eq(f'fresh_{seed}_last')].normalized_mse.mean();checkpoint_rows.append([seed,str(v['best_step']),f"{v['best_train']:.4f} / {v['last']['train']:.4f}",f"{v['best_val']:.4f} / {v['last']['val']:.4f}",f'{best_test:.4f} / {last_test:.4f}'])
table(['Seed','Best step','Train MSE best / last','Validation MSE best / last','Test MSE best / last'],checkpoint_rows,[50,60,130,135,136])
p('The final checkpoints also worsen held-out canonical test MSE: seed 711 goes from 0.352 to 0.381; seed 712 from 0.344 to 0.395. This supports late overfitting beyond the fact that validation selected an earlier minimum.')
p('Overfitting means improving training fit stops transferring to new data, typically with validation worsening while training keeps improving. A train/test gap also reflects geographic shift and finite sampling. Underfitting is not established simply because another estimator is better: insufficient optimization, limited data, missing information and the model family must be separated. This experiment uses a finite training budget, not a proof of asymptotic convergence.')
page();title('Did it learn only one grid pattern?');image('mask_generalization.png',h=195)
p('Canonical is the exact training mask. Complement swaps every visible and hidden square. Shifted translates the grid horizontally by half a square. The model did not optimize on these altered mask inputs. At 200 m a one-cell shift duplicates the complement, so that duplicate condition is omitted.')
rs=[]
for size in [.2,.4,.8,1.6]:
 r=[f'{size*1000:.0f} m']
 for region,variant in [('train','canonical'),('train','complement'),('test','canonical'),('test','complement'),('test','shifted')]:
  q=rows(region,variant);r.append(f'{q.loc[size,"skill"]:.3f}' if size in q.index else 'Duplicate omitted')
 rs.append(r)
table(['Side','Train same','Train swapped','Test same','Test swapped','Test shifted'],rs,[65,89,89,89,89,90])
p('On new geography, swapping colours changes mean skill by at most about 0.3 percentage points, and half-square shifts by less than 0.8 points. The networks do not rely solely on one grid phase. But on training ground, 1,600 m skill falls from 0.942 on exact replay to 0.800 with swapped squares: memorization contributes to the training advantage.')
p('These are mean skills. A large drop on swapped or shifted masks reveals dependence on the training pattern. Altered-mask scores on training ground are still not independent generalization: those field values were present in training images, even when some were visible rather than scored as targets. New geography with new masks is the stronger test.')
p('Good chessboard results would not imply good boundary extrapolation. Chessboard holes have nearby surveyed neighbours on several sides. Beyond a real survey boundary, that surrounding information does not exist.')
page();title('Comparison with established references');image('references.png',h=190)
rs=[]
for size in [.2,.4,.8,1.6]:
 out=[f'{size*1000:.0f} m']
 for method in ['fresh_711_best','fresh_712_best','original_G','gaussian','linear']:
  q=C[C.region.eq('test')&C.size_km.eq(size)&C.method.eq(method)].iloc[0];out.append(f'{q.mean_skill:.3f}')
 rs.append(out)
table(['Side','New 711','New 712','Original G','Gaussian','Linear'],rs,[65,89,89,89,89,90])
p('All methods receive the identical visible pixels and mask for each case and are scored on hidden pixels only. The new networks use the fixed 32-window bank. Original G and the Gaussian spectrum were fitted with a broader training-region sample. They are informative references, not equal-training-budget competitors. Gaussian uses ordinary kriging with the existing train-region spectrum; linear triangulation uses nearest fallback at the convex-hull boundary.')
p('Original G fails severely on one-cell (200 m) checkerboards: mean skill is -11.91 and mean RMS is 418 nT. Its own original inference wrapper reproduces this, so it is not a channel-order discrepancy in the new adapter. That geometry was outside its training mask sizes. Targeted fresh training removes this failure, demonstrating why the original result cannot be attributed to neural capacity alone.')
p('Low map RMSE and high reconstruction skill do not guarantee navigation performance. The filled-map navigator still needs its uncertainty and correlation model checked. No new navigation flights or destination-miss results are claimed here.')
page();title('A predefined held-out map example');image('example.png',w=450)
p('First geographic test window, 800 m squares, selected by index rather than by prediction quality. Top: the full reference, Gaussian reconstruction and new seed-711 reconstruction. Bottom: the input with hidden cells blank, then reconstruction errors on hidden cells. Error colours clip at +/-100 nT. Known pixels are restored exactly; metrics exclude them.')
head('What can be concluded')
p('This experiment tests whether smaller, regular holes are learnable, whether exact training examples are misleadingly easy, and whether learned rules transfer to new masks and geography. The loss curves, best-versus-last checkpoints and both seeds should be interpreted together. Training-area accuracy is not an operational accuracy claim.')
p('The older model’s deep-mask mismatch remains a different issue. The new square sizes keep hidden points close to known ground and score every hidden pixel, removing that particular 3 km-supervision mismatch. Results remain limited to one coarsened GSI survey and overlapping patches.')
head('Reproduction and evidence');p('PLAN.json records the source hash, source-grid hashes, dimensions and schedule. train_seed*.jsonl records step-zero and full-set learning curves. training_done_*.json and presentations_*.npy record actual training. Models retain both selected and last checkpoints. all_scores.csv contains every method/window/mask score; summary.csv and comparison_table.csv contain grouped metrics. checks.json verifies split membership, 50% masks, complementary/shifted geometry and hidden-value input invariance.')
p('Methodological reference: scikit-learn validation and learning curves, https://scikit-learn.org/stable/modules/learning_curve . This reference explains interpretation; all numerical results above come from the saved experiment.')

def footer(canvas,doc):
 canvas.saveState();canvas.setFont('Helvetica',8);canvas.setFillColor(colors.HexColor('#677b7e'));canvas.drawString(40,24,'Checkerboard GSI reconstruction | fresh training, no navigation rerun');canvas.drawRightString(555,24,str(doc.page));canvas.restoreState()
SimpleDocTemplate(str(R/'CHECKERBOARD_REPORT.pdf'),pagesize=(595.28,841.89),leftMargin=40,rightMargin=40,topMargin=35,bottomMargin=38).build(story,onFirstPage=footer,onLaterPages=footer)
(R/'REPORT.html').write_text('<!doctype html><meta charset="utf-8"><title>Checkerboard fitting study</title><style>body{font:16px/1.55 system-ui;max-width:1100px;margin:40px auto;color:#183138}img{width:100%;height:auto}table{border-collapse:collapse;font-size:14px}td,th{padding:9px;border:1px solid #cdd;text-align:left}th{background:#e5f0f0}h1{margin-top:45px}</style>'+''.join(web));print('Report written')
