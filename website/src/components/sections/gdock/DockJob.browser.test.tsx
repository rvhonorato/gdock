import { describe, it, expect } from 'vitest';
import { render, waitFor, within } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import '@testing-library/jest-dom/vitest';
import { DockJob } from './DockJob';
import complexRaw from 'virtual:complex-cif';

function makeCifFile(name: string, content: string): File {
  return new File([content], name, { type: 'chemical/x-mmcif' });
}

type User = ReturnType<typeof userEvent.setup>;

// Upload the two-chain file as one partner and pick the chain.
async function uploadChain(user: User, container: HTMLElement, label: 'Receptor' | 'Ligand', chain: string) {
  const view = within(container);
  await user.upload(view.getByLabelText(`${label} file`), makeCifFile('2oob.cif', complexRaw));
  await user.selectOptions(await view.findByLabelText(`${label} chain`), chain);
}

function residueSelect(container: HTMLElement, label: 'Receptor' | 'Ligand') {
  return within(container).getByLabelText<HTMLSelectElement>(`${label} residue`);
}

// Upload both partners and add the first available restraint pair.
async function uploadAndAddRestraint(user: User, container: HTMLElement) {
  await uploadChain(user, container, 'Receptor', 'A');
  await uploadChain(user, container, 'Ligand', 'B');

  await waitFor(() => {
    expect(residueSelect(container, 'Receptor')).not.toBeDisabled();
    expect(residueSelect(container, 'Ligand')).not.toBeDisabled();
  });

  for (const label of ['Receptor', 'Ligand'] as const) {
    const select = residueSelect(container, label);
    await user.selectOptions(select, select.options[1].value);
  }
  await user.click(within(container).getByRole('button', { name: 'Add' }));
}

describe('DockJob (real WASM)', () => {
  it('renders description, upload areas, restraints section and disabled dock button', () => {
    const { container } = render(<DockJob />);
    expect(within(container).getByText(/upload a receptor and ligand mmcif/i)).toBeInTheDocument();
    expect(within(container).getByText('Receptor')).toBeInTheDocument();
    expect(within(container).getByText('Ligand')).toBeInTheDocument();
    expect(within(container).getByText('Restraints')).toBeInTheDocument();
    expect(within(container).getByRole('button', { name: /dock/i })).toBeDisabled();
  });

  it('shows the filename after an upload', async () => {
    const user = userEvent.setup();
    const { container } = render(<DockJob />);
    await user.upload(within(container).getByLabelText('Ligand file'), makeCifFile('2oob.cif', complexRaw));
    expect(await within(container).findByText('2oob.cif')).toBeInTheDocument();
  });

  it('fills the residue select only after a chain is chosen', async () => {
    const user = userEvent.setup();
    const { container } = render(<DockJob />);
    expect(residueSelect(container, 'Receptor')).toBeDisabled();
    await user.upload(within(container).getByLabelText('Receptor file'), makeCifFile('2oob.cif', complexRaw));
    await within(container).findByLabelText('Receptor chain');
    expect(residueSelect(container, 'Receptor')).toBeDisabled();

    await user.selectOptions(within(container).getByLabelText('Receptor chain'), 'A');
    await waitFor(() => expect(residueSelect(container, 'Receptor')).not.toBeDisabled());
    expect(residueSelect(container, 'Receptor').options.length).toBeGreaterThan(1);
  });

  it('shows restraint pair and enables dock button after adding pair', async () => {
    const user = userEvent.setup();
    const { container } = render(<DockJob />);
    await uploadAndAddRestraint(user, container);
    expect(within(container).getByText('↔')).toBeInTheDocument();
    expect(within(container).getByRole('button', { name: /dock/i })).not.toBeDisabled();
  });

  it('clears all restraints when Clear all is clicked', async () => {
    const user = userEvent.setup();
    const { container } = render(<DockJob />);
    await uploadAndAddRestraint(user, container);
    expect(within(container).getByText('↔')).toBeInTheDocument();
    await user.click(within(container).getByRole('button', { name: /clear all/i }));
    expect(within(container).queryByText('↔')).not.toBeInTheDocument();
    expect(within(container).getByRole('button', { name: /dock/i })).toBeDisabled();
  });

  it('runs docking and shows the decoys', async () => {
    const user = userEvent.setup();
    const { container } = render(<DockJob />);
    await uploadAndAddRestraint(user, container);

    await user.click(within(container).getByRole('button', { name: /dock/i }));

    await within(container).findByText('Results', {}, { timeout: 240_000 });

    // Stats panel
    expect(within(container).getByText('generations')).toBeInTheDocument();
    expect(within(container).getByText('total runtime')).toBeInTheDocument();
    // The run writes the trace, and the selection writes the models, so both
    // files are offered.
    expect(within(container).getByRole('button', { name: /download models\.cif/i })).toBeInTheDocument();
    expect(within(container).getByRole('button', { name: /download run\.cif/i })).toBeInTheDocument();

    expect(within(container).getByText('decoy 1')).toBeInTheDocument();

    // Numeric cells (score, vdw, elec, desolv, air, cluster) contain finite
    // numbers. The cluster column of a decoy that is not a centre shows '—'.
    const cells = Array.from(container.querySelectorAll<HTMLElement>('td.font-mono.tabular-nums'))
      .filter(c => c.textContent !== '—');
    expect(cells.length).toBeGreaterThan(0);
    cells.forEach(cell => {
      expect(isFinite(parseFloat(cell.textContent ?? ''))).toBe(true);
    });
    // The selection uses the 'rank' criterion, so no decoy is a cluster
    // centre and every row shows '—' in the cluster column.
    const rows = within(container).getAllByText(/^decoy \d+$/).length;
    const dashes = within(container).queryAllByText('—').length;
    expect(dashes).toBeGreaterThanOrEqual(rows);

    // A new criterion picks the models again from the run file. This needs no
    // new docking, so it is fast.
    await user.selectOptions(within(container).getByLabelText('Selection criterion'), 'cluster');
    await waitFor(() => {
      const clusters = within(container).getAllByText(/^decoy \d+$/).length;
      expect(clusters).toBeGreaterThan(0);
      // Every decoy is now a cluster centre, so the cluster column has sizes.
      expect(within(container).queryAllByText('—').length).toBe(0);
    }, { timeout: 30_000 });

    // 'top' limits how many models the selection gives.
    await user.selectOptions(within(container).getByLabelText('How many models'), '1');
    await waitFor(() => {
      expect(within(container).getAllByText(/^decoy \d+$/)).toHaveLength(1);
    }, { timeout: 30_000 });
  }, 250_000);
});
