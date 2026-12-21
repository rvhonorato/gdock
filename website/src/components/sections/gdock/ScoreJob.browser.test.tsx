import { describe, it, expect } from 'vitest';
import { render, waitFor, within } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import '@testing-library/jest-dom/vitest';
import { ScoreJob } from './ScoreJob';
import complexRaw from '../../../__fixtures__/2oob.cif?raw';

function makeCifFile(name: string, content: string): File {
  return new File([content], name, { type: 'chemical/x-mmcif' });
}

type User = ReturnType<typeof userEvent.setup>;

// Upload the two-chain file as one partner and pick the chain.
async function uploadChain(user: User, container: HTMLElement, label: 'Receptor' | 'Ligand', chain: string, content = complexRaw, name = '2oob.cif') {
  const view = within(container);
  await user.upload(view.getByLabelText(`${label} file`), makeCifFile(name, content));
  await user.selectOptions(await view.findByLabelText(`${label} chain`), chain);
}

async function uploadBoth(user: User, container: HTMLElement) {
  await uploadChain(user, container, 'Receptor', 'A');
  await uploadChain(user, container, 'Ligand', 'B');
}

function valueCells(container: HTMLElement) {
  return Array.from(container.querySelectorAll<HTMLElement>('td.font-mono'))
    .map(c => parseFloat(c.textContent ?? ''));
}

describe('ScoreJob (real WASM)', () => {
  it('renders description and upload areas', () => {
    const { container } = render(<ScoreJob />);
    expect(within(container).getByText(/upload a receptor and ligand mmcif/i)).toBeInTheDocument();
    expect(within(container).getByText('Receptor')).toBeInTheDocument();
    expect(within(container).getByText('Ligand')).toBeInTheDocument();
  });

  it('shows the filename and a chain picker for a file with two chains', async () => {
    const user = userEvent.setup();
    const { container } = render(<ScoreJob />);
    const view = within(container);
    await user.upload(view.getByLabelText('Receptor file'), makeCifFile('2oob.cif', complexRaw));
    expect(await view.findByText('2oob.cif')).toBeInTheDocument();
    const picker = await view.findByLabelText('Receptor chain');
    const chains = Array.from((picker as HTMLSelectElement).options).map(o => o.value);
    expect(chains).toEqual(['', 'A', 'B']);
  });

  it('shows an error for a file that is not mmCIF', async () => {
    const user = userEvent.setup();
    const { container } = render(<ScoreJob />);
    await user.upload(within(container).getByLabelText('Ligand file'), makeCifFile('x.cif', 'not a cif'));
    await waitFor(() => expect(container.querySelector('p.text-red-600')?.textContent).toBeTruthy());
    expect(within(container).queryByText('x.cif')).not.toBeInTheDocument();
  });

  it('shows Mol* viewer container after a chain is chosen', async () => {
    const user = userEvent.setup();
    const { container } = render(<ScoreJob />);
    // MolstarViewer renders a div with an explicit height style — absent before any upload
    expect(container.querySelector('div[style*="height"]')).toBeNull();
    await uploadChain(user, container, 'Receptor', 'A');
    await waitFor(() =>
      expect(container.querySelector('div[style*="height"]')).toBeTruthy()
    );
  });

  it('returns numeric energy scores after both chains are chosen', async () => {
    const user = userEvent.setup();
    const { container } = render(<ScoreJob />);
    await uploadBoth(user, container);

    // Wait for the results table — WASM initialises on first call
    await within(container).findByText('VDW', {}, { timeout: 15000 });

    expect(within(container).getByText('Electrostatic')).toBeInTheDocument();
    expect(within(container).getByText('Desolvation')).toBeInTheDocument();
    expect(within(container).getByText('Total (weighted)')).toBeInTheDocument();
    expect(within(container).getByText(/Weights: VDW×0\.4/)).toBeInTheDocument();

    const cells = valueCells(container);
    expect(cells.length).toBe(5);
    cells.forEach(value => expect(isFinite(value)).toBe(true));
  });

  it('total equals the weighted sum VDW×0.4 + Elec×0.05 + Desolv×3.4 + Clash×1', async () => {
    const user = userEvent.setup();
    const { container } = render(<ScoreJob />);
    await uploadBoth(user, container);
    await within(container).findByText('VDW', {}, { timeout: 15000 });

    const [vdw, elec, desolv, clash, total] = valueCells(container);
    expect(total).toBeCloseTo(vdw * 0.4 + elec * 0.05 + desolv * 3.4 + clash, 3);
  });

  it('re-scores when the chosen chain changes', async () => {
    const user = userEvent.setup();
    const { container } = render(<ScoreJob />);
    await uploadBoth(user, container);
    await within(container).findByText('VDW', {}, { timeout: 15000 });
    const firstTotal = valueCells(container)[4];

    // Chain B against itself: a very different complex.
    await user.selectOptions(within(container).getByLabelText('Receptor chain'), 'B');
    await waitFor(() => expect(valueCells(container)[4]).not.toBeCloseTo(firstTotal, 1), { timeout: 15000 });
  });
});
